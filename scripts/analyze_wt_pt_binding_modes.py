#!/usr/bin/env python3
"""
Analyze WT vs pT FlexPepDock decoys:
  1) receptor contact frequency (which receptor residues are within cutoff of peptide)
  2) rough clustering of peptide poses after aligning receptor (RMSD on peptide CA)

Designed for this repo's folder layout:
  - scorefiles: docking_runs/scorefiles/{WT_250,pT_250}/*.sc
  - decoys:     docking_runs/flexpepdock_decoys/{WT_250,pT_250}/{start_stem}/{description}.pdb

Outputs:
  - wt_contacts.tsv / pt_contacts.tsv / contact_diff.tsv
  - wt_clusters.tsv / pt_clusters.tsv

Note:
  - We analyze top-K decoys by I_sc (lower is better).
  - For pT, we also report if any Lys/Arg basic N atoms are within cutoff of phosphate oxygens.
"""

from __future__ import annotations

import argparse
import math
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

from Bio.PDB import PDBParser, Superimposer


@dataclass(frozen=True)
class DecoyRow:
    start_stem: str
    description: str
    I_sc: float
    total_score: float | None


def parse_scorefile(path: Path) -> list[dict[str, str]]:
    header: list[str] | None = None
    out: list[dict[str, str]] = []
    for ln in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not ln.startswith("SCORE:"):
            continue
        parts = ln.split()
        if len(parts) < 3:
            continue
        if parts[1] == "total_score" or (header is None and "description" in parts):
            header = parts[1:]
            continue
        if header is None:
            continue
        vals = parts[1:]
        if len(vals) != len(header):
            continue
        out.append({k: v for k, v in zip(header, vals, strict=True)})
    return out


def load_decoy_rows(score_dir: Path) -> list[DecoyRow]:
    rows: list[DecoyRow] = []
    for sc in sorted(score_dir.glob("*.sc")):
        start_stem = sc.stem
        for r in parse_scorefile(sc):
            if "description" not in r or "I_sc" not in r:
                continue
            try:
                isc = float(r["I_sc"])
            except ValueError:
                continue
            ts = None
            if "total_score" in r:
                try:
                    ts = float(r["total_score"])
                except ValueError:
                    ts = None
            rows.append(DecoyRow(start_stem=start_stem, description=r["description"], I_sc=isc, total_score=ts))
    return rows


def pdb_path(decoy_root: Path, row: DecoyRow) -> Path:
    return decoy_root / row.start_stem / f"{row.description}.pdb"


def _dist2(a, b) -> float:
    ax, ay, az = a.coord
    bx, by, bz = b.coord
    return (ax - bx) ** 2 + (ay - by) ** 2 + (az - bz) ** 2


def iter_atoms(struct, chain_id: str | None = None, heavy_only: bool = True):
    for a in struct.get_atoms():
        if heavy_only and a.element == "H":
            continue
        r = a.get_parent()
        c = r.get_parent()
        if chain_id and c.id != chain_id:
            continue
        yield a


def iter_residues(struct, chain_id: str | None = None):
    model = next(struct.get_models())
    for ch in model.get_chains():
        if chain_id and ch.id != chain_id:
            continue
        for r in ch.get_residues():
            if r.id[0] != " ":
                continue
            yield ch.id, int(r.id[1]), r


def contact_residues(struct, cutoff: float, peptide_chain: str = "X") -> set[tuple[str, int, str]]:
    pep = [a for a in iter_atoms(struct, chain_id=peptide_chain, heavy_only=True)]
    rec = []
    for a in iter_atoms(struct, chain_id=None, heavy_only=True):
        r = a.get_parent()
        c = r.get_parent()
        if c.id == peptide_chain:
            continue
        rec.append(a)
    cutoff2 = cutoff * cutoff
    hits: set[tuple[str, int, str]] = set()
    for pa in pep:
        for ra in rec:
            if _dist2(pa, ra) <= cutoff2:
                rr = ra.get_parent()
                rc = rr.get_parent()
                hits.add((rc.id, int(rr.id[1]), rr.resname.strip()))
    return hits


def receptor_ca_atoms(struct, peptide_chain: str = "X"):
    model = next(struct.get_models())
    atoms = []
    for ch in model.get_chains():
        if ch.id == peptide_chain:
            continue
        for r in ch.get_residues():
            if r.id[0] != " ":
                continue
            if "CA" in r:
                atoms.append(r["CA"])
    return atoms


def peptide_ca_atoms(struct, peptide_chain: str = "X"):
    model = next(struct.get_models())
    atoms = []
    ch = model[peptide_chain]
    for r in ch.get_residues():
        if r.id[0] != " ":
            continue
        if "CA" in r:
            atoms.append(r["CA"])
    return atoms


def align_to_reference(ref_struct, mob_struct, peptide_chain: str = "X") -> None:
    ref = receptor_ca_atoms(ref_struct, peptide_chain=peptide_chain)
    mob = receptor_ca_atoms(mob_struct, peptide_chain=peptide_chain)
    n = min(len(ref), len(mob))
    if n < 20:
        raise ValueError("Too few receptor CA atoms to align")
    sup = Superimposer()
    sup.set_atoms(ref[:n], mob[:n])
    sup.apply(list(mob_struct.get_atoms()))


def rmsd_peptide_ca(ref_struct, mob_struct, peptide_chain: str = "X") -> float:
    ref = peptide_ca_atoms(ref_struct, peptide_chain=peptide_chain)
    mob = peptide_ca_atoms(mob_struct, peptide_chain=peptide_chain)
    n = min(len(ref), len(mob))
    if n < 5:
        raise ValueError("Too few peptide CA atoms for RMSD")
    s = 0.0
    for i in range(n):
        s += _dist2(ref[i], mob[i])
    return math.sqrt(s / n)


def greedy_cluster(paths: list[Path], rmsd_cut: float, peptide_chain: str = "X") -> list[list[Path]]:
    parser = PDBParser(QUIET=True)
    structs = [(p, parser.get_structure(p.name, p.as_posix())) for p in paths]
    clusters: list[list[Path]] = []
    used = set()
    for i, (p_ref, s_ref) in enumerate(structs):
        if i in used:
            continue
        members = [p_ref]
        used.add(i)
        for j, (p_m, s_m) in enumerate(structs):
            if j in used:
                continue
            # align receptor before RMSD on peptide
            try:
                align_to_reference(s_ref, s_m, peptide_chain=peptide_chain)
                r = rmsd_peptide_ca(s_ref, s_m, peptide_chain=peptide_chain)
            except Exception:
                continue
            if r <= rmsd_cut:
                used.add(j)
                members.append(p_m)
        clusters.append(members)
    clusters.sort(key=len, reverse=True)
    return clusters


def pT_phosphate_basic_contacts(struct, cutoff: float, peptide_chain: str = "X") -> list[tuple[float, str, int, str, str, str]]:
    # Returns list of (dist, chain, resi, resn, atomname, phos_atomname)
    targets = []
    for a in iter_atoms(struct, chain_id=peptide_chain, heavy_only=True):
        r = a.get_parent()
        if r.resname.strip() != "TPO":
            continue
        if a.name.strip() in {"O1P", "O2P", "O3P"}:
            targets.append(a)
    if not targets:
        return []
    cutoff2 = cutoff * cutoff
    hits = []
    for a in iter_atoms(struct, chain_id=None, heavy_only=True):
        r = a.get_parent()
        c = r.get_parent()
        if c.id == peptide_chain:
            continue
        if r.resname.strip() not in {"LYS", "ARG"}:
            continue
        if a.name.strip() not in {"NZ", "NE", "NH1", "NH2"}:
            continue
        for t in targets:
            d2 = _dist2(a, t)
            if d2 <= cutoff2:
                hits.append((math.sqrt(d2), c.id, int(r.id[1]), r.resname.strip(), a.name.strip(), t.name.strip()))
    hits.sort(key=lambda x: x[0])
    return hits


def analyze_group(
    score_dir: Path,
    decoy_root: Path,
    out_prefix: str,
    out_dir: Path,
    topk: int,
    contact_cutoff: float,
    rmsd_cut: float,
    peptide_chain: str = "X",
    is_phospho: bool = False,
) -> dict[str, object]:
    rows = load_decoy_rows(score_dir)
    rows_sorted = sorted(rows, key=lambda r: r.I_sc)[:topk]
    parser = PDBParser(QUIET=True)

    existing = []
    missing = 0
    for r in rows_sorted:
        p = pdb_path(decoy_root, r)
        if p.exists():
            existing.append((r, p))
        else:
            missing += 1

    contact_counts: Counter[tuple[str, int, str]] = Counter()
    phospho_hits_total: Counter[tuple[str, int, str]] = Counter()
    for r, p in existing:
        st = parser.get_structure(p.name, p.as_posix())
        for hit in contact_residues(st, cutoff=contact_cutoff, peptide_chain=peptide_chain):
            contact_counts[hit] += 1
        if is_phospho:
            ph = pT_phosphate_basic_contacts(st, cutoff=contact_cutoff, peptide_chain=peptide_chain)
            for _, ch, resi, resn, *_ in ph[:10]:
                phospho_hits_total[(ch, resi, resn)] += 1

    contacts_path = out_dir / f"{out_prefix}_contacts.tsv"
    contacts_path.parent.mkdir(parents=True, exist_ok=True)
    with contacts_path.open("w", encoding="utf-8") as f:
        f.write("chain\tresi\tresn\tcount\tfraction\n")
        for (ch, resi, resn), n in contact_counts.most_common():
            f.write(f"{ch}\t{resi}\t{resn}\t{n}\t{n/len(existing):.4f}\n")

    clusters = greedy_cluster([p for _, p in existing], rmsd_cut=rmsd_cut, peptide_chain=peptide_chain)
    clusters_path = out_dir / f"{out_prefix}_clusters.tsv"
    with clusters_path.open("w", encoding="utf-8") as f:
        f.write("cluster\tsize\trepresentative\n")
        for i, mem in enumerate(clusters, start=1):
            f.write(f"{i}\t{len(mem)}\t{mem[0].name}\n")

    phospho_path = None
    if is_phospho:
        phospho_path = out_dir / f"{out_prefix}_phosphate_nearby_basic.tsv"
        with phospho_path.open("w", encoding="utf-8") as f:
            f.write("chain\tresi\tresn\tcount_in_topk\n")
            for (ch, resi, resn), n in phospho_hits_total.most_common():
                f.write(f"{ch}\t{resi}\t{resn}\t{n}\n")

    return {
        "n_score_rows": len(rows),
        "n_topk": len(rows_sorted),
        "n_existing_pdb": len(existing),
        "n_missing_pdb": missing,
        "contacts_path": contacts_path,
        "clusters_path": clusters_path,
        "phospho_path": phospho_path,
        "clusters": clusters,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--wt_score_dir", type=Path, required=True)
    ap.add_argument("--wt_decoy_root", type=Path, required=True)
    ap.add_argument("--pt_score_dir", type=Path, required=True)
    ap.add_argument("--pt_decoy_root", type=Path, required=True)
    ap.add_argument("--out_dir", type=Path, default=Path("docking_runs/analysis"))
    ap.add_argument("--topk", type=int, default=100)
    ap.add_argument("--contact_cutoff", type=float, default=4.0)
    ap.add_argument("--rmsd_cut", type=float, default=3.0)
    ap.add_argument("--peptide_chain", type=str, default="X")
    args = ap.parse_args()

    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    wt = analyze_group(
        score_dir=args.wt_score_dir.resolve(),
        decoy_root=args.wt_decoy_root.resolve(),
        out_prefix="WT",
        out_dir=out_dir,
        topk=args.topk,
        contact_cutoff=args.contact_cutoff,
        rmsd_cut=args.rmsd_cut,
        peptide_chain=args.peptide_chain,
        is_phospho=False,
    )
    pt = analyze_group(
        score_dir=args.pt_score_dir.resolve(),
        decoy_root=args.pt_decoy_root.resolve(),
        out_prefix="pT777",
        out_dir=out_dir,
        topk=args.topk,
        contact_cutoff=args.contact_cutoff,
        rmsd_cut=args.rmsd_cut,
        peptide_chain=args.peptide_chain,
        is_phospho=True,
    )

    # diff contacts (by fraction)
    def load_contacts(path: Path) -> dict[tuple[str, int, str], float]:
        d: dict[tuple[str, int, str], float] = {}
        for i, ln in enumerate(path.read_text(encoding="utf-8").splitlines()):
            if i == 0:
                continue
            ch, resi, resn, count, frac = ln.split("\t")
            d[(ch, int(resi), resn)] = float(frac)
        return d

    wt_c = load_contacts(wt["contacts_path"])
    pt_c = load_contacts(pt["contacts_path"])
    keys = set(wt_c) | set(pt_c)
    diff_path = out_dir / "contact_diff.tsv"
    with diff_path.open("w", encoding="utf-8") as f:
        f.write("chain\tresi\tresn\tWT_frac\tpT_frac\tdiff(pT-WT)\n")
        rows = []
        for k in keys:
            w = wt_c.get(k, 0.0)
            p = pt_c.get(k, 0.0)
            rows.append((p - w, k, w, p))
        for diff, (ch, resi, resn), w, p in sorted(rows, key=lambda x: x[0], reverse=True):
            f.write(f"{ch}\t{resi}\t{resn}\t{w:.4f}\t{p:.4f}\t{diff:.4f}\n")

    print("[OK] WT contacts :", wt["contacts_path"])
    print("[OK] pT contacts :", pt["contacts_path"])
    print("[OK] contact diff:", diff_path)
    print("[OK] WT clusters :", wt["clusters_path"])
    print("[OK] pT clusters :", pt["clusters_path"])
    if pt["phospho_path"]:
        print("[OK] pT phosphate nearby basic:", pt["phospho_path"])

    # quick convergence summary
    def top_clusters(clusters, n=5):
        return [(len(c), c[0].name) for c in clusters[:n]]

    print("[WT] top clusters:", top_clusters(wt["clusters"]))
    print("[pT] top clusters:", top_clusters(pt["clusters"]))


if __name__ == "__main__":
    main()


