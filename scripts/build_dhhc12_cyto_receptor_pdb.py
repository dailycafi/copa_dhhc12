#!/usr/bin/env python3
"""
Build a DHHC12 cytosolic receptor PDB from the AlphaFold full-length PDB + TMR annotation.

Why:
  - FlexPepDock needs a receptor *PDB* (not just FASTA).
  - Your repo already has the cytosolic segments definition in membrane/TMRs.gff3.
  - The "inside" segments are discontinuous; we output them as separate chains (A, B, C...),
    avoiding artificial covalent connections across deleted TM helices.

Outputs (defaults under docking_inputs/dhhc12/):
  - ZDHHC12_cyto_segments_from_AF.pdb
  - ZDHHC12_cyto_segments_map.tsv (chain + new_resnum -> original PDB resnum)
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path

from Bio.PDB import PDBIO, PDBParser
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure


@dataclass(frozen=True)
class Region:
    label: str
    start: int  # 1-based inclusive, as in GFF3
    end: int    # 1-based inclusive


def parse_tmrs_gff3(path: Path, seq_id_contains: str | None = None) -> list[Region]:
    regions: list[Region] = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 4:
                continue
            seqid, feature, start_s, end_s = cols[0], cols[1], cols[2], cols[3]
            if seq_id_contains and seq_id_contains not in seqid:
                continue
            if feature not in {"inside", "outside", "TMhelix"}:
                continue
            try:
                start = int(start_s)
                end = int(end_s)
            except ValueError:
                continue
            regions.append(Region(feature, start, end))
    if not regions:
        raise ValueError(f"No regions parsed from {path}")
    regions.sort(key=lambda r: (r.start, r.end))
    return regions


def _copy_atom(a: Atom) -> Atom:
    # Bio.PDB Atom.copy() exists, but we keep this explicit to control fields.
    return Atom(
        name=a.name,
        coord=a.coord.copy(),
        bfactor=float(a.bfactor),
        occupancy=float(a.occupancy),
        altloc=a.altloc,
        fullname=a.fullname,
        serial_number=0,
        element=a.element,
    )


def build_cyto_segments_pdb(
    af_pdb: Path,
    tmrs_gff3: Path,
    out_pdb: Path,
    out_map_tsv: Path,
    seqid_filter: str = "Q8VC90",
    chain_ids: str = "ABCDEF",
    include_label: str = "inside",
) -> None:
    regions = parse_tmrs_gff3(tmrs_gff3, seq_id_contains=seqid_filter)
    segs = [r for r in regions if r.label == include_label]
    if not segs:
        raise ValueError(f"No '{include_label}' segments found after filtering by '{seqid_filter}'.")
    if len(segs) > len(chain_ids):
        raise ValueError(f"Need >= {len(segs)} chain IDs, got {len(chain_ids)} in '{chain_ids}'.")

    parser = PDBParser(QUIET=True)
    st = parser.get_structure("af", af_pdb.as_posix())
    model = next(st.get_models())
    chain = next(model.get_chains())

    # Build a mapping from original PDB residue number (resseq) -> residue object
    orig_res_by_resseq: dict[int, Residue] = {}
    for r in chain.get_residues():
        if r.id[0] != " ":
            continue
        orig_res_by_resseq[int(r.id[1])] = r

    out = Structure("ZDHHC12_CYTO")
    out_model = Model(0)
    out.add(out_model)

    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    out_map_tsv.parent.mkdir(parents=True, exist_ok=True)

    map_lines: list[str] = ["chain\tnew_resnum\torig_resnum\torig_resname"]

    for seg_i, seg in enumerate(segs):
        ch_id = chain_ids[seg_i]
        out_chain = Chain(ch_id)
        out_model.add(out_chain)

        new_resnum = 0
        for orig_resnum in range(seg.start, seg.end + 1):
            orig = orig_res_by_resseq.get(orig_resnum)
            if orig is None:
                # AlphaFold may have missing residues; skip but keep going.
                continue
            if orig.resname.strip() == "HOH":
                continue

            new_resnum += 1
            new_res = Residue((" ", new_resnum, " "), orig.resname, orig.segid)
            for a in orig.get_atoms():
                if a.altloc not in (" ", "A"):
                    continue
                new_res.add(_copy_atom(a))
            out_chain.add(new_res)
            map_lines.append(f"{ch_id}\t{new_resnum}\t{orig_resnum}\t{orig.resname.strip()}")

    io = PDBIO()
    io.set_structure(out)
    io.save(out_pdb.as_posix())

    out_map_tsv.write_text("\n".join(map_lines) + "\n", encoding="utf-8")

    print(f"[OK] receptor PDB: {out_pdb}")
    print(f"[OK] map TSV    : {out_map_tsv}")
    print("[INFO] segments :", ", ".join([f"{s.start}-{s.end}" for s in segs]))
    print("[INFO] chains   :", ", ".join([chain_ids[i] for i in range(len(segs))]))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument(
        "--af_pdb",
        type=Path,
        default=Path("dhhc12/structure/AF-Q8VC90-F1-model_v6.pdb"),
        help="AlphaFold full-length DHHC12 PDB",
    )
    ap.add_argument("--tmrs_gff3", type=Path, default=Path("membrane/TMRs.gff3"))
    ap.add_argument("--seqid_filter", type=str, default="Q8VC90")
    ap.add_argument("--include_label", type=str, default="inside", choices=["inside", "outside", "TMhelix"])
    ap.add_argument("--chain_ids", type=str, default="ABCDEF")
    ap.add_argument(
        "--out_pdb",
        type=Path,
        default=Path("docking_inputs/dhhc12/ZDHHC12_cyto_segments_from_AF.pdb"),
    )
    ap.add_argument(
        "--out_map_tsv",
        type=Path,
        default=Path("docking_inputs/dhhc12/ZDHHC12_cyto_segments_map.tsv"),
    )
    args = ap.parse_args()

    repo = args.repo.resolve()
    af_pdb = (repo / args.af_pdb).resolve()
    tmrs_gff3 = (repo / args.tmrs_gff3).resolve()
    out_pdb = (repo / args.out_pdb).resolve()
    out_map_tsv = (repo / args.out_map_tsv).resolve()

    if not af_pdb.exists():
        raise FileNotFoundError(af_pdb)
    if not tmrs_gff3.exists():
        raise FileNotFoundError(tmrs_gff3)

    build_cyto_segments_pdb(
        af_pdb=af_pdb,
        tmrs_gff3=tmrs_gff3,
        out_pdb=out_pdb,
        out_map_tsv=out_map_tsv,
        seqid_filter=args.seqid_filter,
        chain_ids=args.chain_ids,
        include_label=args.include_label,
    )


if __name__ == "__main__":
    main()


