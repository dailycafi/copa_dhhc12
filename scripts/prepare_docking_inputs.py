#!/usr/bin/env python3
"""
Prepare docking inputs for COPA (ligand peptide around T777) and DHHC12 (cytosolic receptor concat)
from the files already in this repo.

Inputs (default paths relative to repo root):
  - dhhc12/Q8VC90.fasta
  - membrane/TMRs.gff3
  - copa/Q8CIE6.fasta

Outputs (default under ./docking_inputs/):
  - dhhc12/ZDHHC12_cyto_concat.fasta
  - dhhc12/ZDHHC12_cyto_map.tsv
  - copa/COPA_T777_peptides.fasta  (15/21/31 aa, WT and pT-labeled copies)
  - copa/COPA_T777_peptides.tsv    (coordinates + sequences)

Notes:
  - This script uses 1-based inclusive coordinates (as in the GFF3).
  - "pT" cannot be encoded in standard FASTA; we output a duplicate record that is clearly labeled "pT777".
    You will implement phosphorylation in the downstream modeling/docking tool (e.g., Modeller/pyRosetta/pepstrmod).
"""

from __future__ import annotations

import argparse
import os
from dataclasses import dataclass
from pathlib import Path
from textwrap import wrap


def read_fasta_one(path: Path) -> tuple[str, str]:
    header = None
    seq_parts: list[str] = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    raise ValueError(f"FASTA contains multiple records; expected one: {path}")
                header = line[1:].strip()
                continue
            seq_parts.append(line)
    if header is None:
        raise ValueError(f"Empty/invalid FASTA: {path}")
    seq = "".join(seq_parts).replace(" ", "").upper()
    if not seq or any(ch for ch in seq if not ("A" <= ch <= "Z")):
        raise ValueError(f"Invalid FASTA sequence in {path}")
    return header, seq


@dataclass(frozen=True)
class Region:
    label: str  # inside/outside/TMhelix
    start: int  # 1-based inclusive
    end: int    # 1-based inclusive

    def __post_init__(self) -> None:
        if self.start < 1 or self.end < self.start:
            raise ValueError(f"Bad region: {self}")


def parse_tmrs_gff3(path: Path, seq_id_contains: str | None = None) -> list[Region]:
    regions: list[Region] = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            # IMPORTANT: don't use .strip() here. Some GFF3-like outputs end lines with
            # trailing TABs for empty columns; strip() would remove them and break splitting.
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 5:
                continue
            seqid, feature, start_s, end_s = cols[0], cols[1], cols[2], cols[3]
            if seq_id_contains and seq_id_contains not in seqid:
                continue
            try:
                start = int(start_s)
                end = int(end_s)
            except ValueError:
                continue
            if feature not in {"inside", "outside", "TMhelix"}:
                continue
            regions.append(Region(feature, start, end))
    if not regions:
        hint = f" (filtered by '{seq_id_contains}')" if seq_id_contains else ""
        raise ValueError(f"No inside/outside/TMhelix regions found in {path}{hint}")
    regions.sort(key=lambda r: (r.start, r.end))
    return regions


def subseq_1based(seq: str, start: int, end: int) -> str:
    return seq[start - 1 : end]


def write_fasta(path: Path, header: str, seq: str, width: int = 60) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as f:
        f.write(f">{header}\n")
        for chunk in wrap(seq, width):
            f.write(chunk + "\n")


def prepare_dhhc12_cyto_concat(
    dhhc12_fasta: Path,
    tmrs_gff3: Path,
    out_dir: Path,
    seqid_filter: str = "Q8VC90",
) -> tuple[Path, Path, list[Region]]:
    hdr, seq = read_fasta_one(dhhc12_fasta)
    regions = parse_tmrs_gff3(tmrs_gff3, seq_id_contains=seqid_filter)
    inside = [r for r in regions if r.label == "inside"]
    if not inside:
        raise ValueError("No inside regions found; cannot build cytosolic concat.")

    parts = [subseq_1based(seq, r.start, r.end) for r in inside]
    cyto = "".join(parts)

    fasta_out = out_dir / "dhhc12" / "ZDHHC12_cyto_concat.fasta"
    map_out = out_dir / "dhhc12" / "ZDHHC12_cyto_map.tsv"

    header = (
        "ZDHHC12_MOUSE_cyto_concat|from "
        + os.path.basename(str(dhhc12_fasta))
        + "|segments "
        + ",".join([f"{r.start}-{r.end}" for r in inside])
    )
    write_fasta(fasta_out, header, cyto)

    map_out.parent.mkdir(parents=True, exist_ok=True)
    with map_out.open("w", encoding="utf-8") as f:
        f.write("concat_pos\torig_pos\torig_region\n")
        cpos = 0
        for idx, r in enumerate(inside, start=1):
            for opos in range(r.start, r.end + 1):
                cpos += 1
                f.write(f"{cpos}\t{opos}\tinside{idx}\n")

    print(f"[DHHC12] FASTA: {fasta_out} (len={len(cyto)})")
    print(f"[DHHC12] MAP : {map_out}")
    print("[DHHC12] Inside segments:", ", ".join([f"{r.start}-{r.end}" for r in inside]))
    print("[DHHC12] Full-length header:", hdr)
    return fasta_out, map_out, regions


def copa_peptides_around_t777(
    copa_fasta: Path,
    out_dir: Path,
    center_pos: int = 777,
    lengths: tuple[int, ...] = (15, 21, 31),
) -> tuple[Path, Path]:
    hdr, seq = read_fasta_one(copa_fasta)
    if center_pos < 1 or center_pos > len(seq):
        raise ValueError(f"COPA center_pos {center_pos} out of range (1..{len(seq)})")
    aa = seq[center_pos - 1]
    if aa != "T":
        raise ValueError(
            f"COPA residue at position {center_pos} is '{aa}', not 'T'. "
            "Please confirm the site numbering / isoform."
        )

    fasta_out = out_dir / "copa" / "COPA_T777_peptides.fasta"
    tsv_out = out_dir / "copa" / "COPA_T777_peptides.tsv"
    fasta_out.parent.mkdir(parents=True, exist_ok=True)

    records: list[tuple[str, str]] = []
    rows: list[str] = ["name\tstart\tend\tlength\tcenter_pos\tseq"]
    for L in lengths:
        if L % 2 == 0:
            raise ValueError(f"Peptide length must be odd, got {L}")
        half = L // 2
        start = center_pos - half
        end = center_pos + half
        if start < 1 or end > len(seq):
            # Clamp to bounds; still produce, but tell the user.
            start = max(1, start)
            end = min(len(seq), end)
        pep = subseq_1based(seq, start, end)
        name_wt = f"COPA_MOUSE_T777_WT_pep{len(pep)}|{start}-{end}"
        name_pt = f"COPA_MOUSE_pT777_pep{len(pep)}|{start}-{end}|NOTE:phosphorylate T at global pos 777"
        records.append((name_wt, pep))
        records.append((name_pt, pep))
        rows.append(f"{name_wt}\t{start}\t{end}\t{len(pep)}\t{center_pos}\t{pep}")
        rows.append(f"{name_pt}\t{start}\t{end}\t{len(pep)}\t{center_pos}\t{pep}")

    with fasta_out.open("w", encoding="utf-8") as f:
        for name, pep in records:
            f.write(f">{name}\n")
            for chunk in wrap(pep, 60):
                f.write(chunk + "\n")

    tsv_out.parent.mkdir(parents=True, exist_ok=True)
    with tsv_out.open("w", encoding="utf-8") as f:
        f.write("\n".join(rows) + "\n")

    print(f"[COPA] FASTA: {fasta_out}")
    print(f"[COPA] TSV : {tsv_out}")
    print(f"[COPA] Full-length header: {hdr}")
    return fasta_out, tsv_out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--dhhc12_fasta", type=Path, default=Path("dhhc12/Q8VC90.fasta"))
    ap.add_argument("--tmrs_gff3", type=Path, default=Path("membrane/TMRs.gff3"))
    ap.add_argument("--copa_fasta", type=Path, default=Path("copa/Q8CIE6.fasta"))
    ap.add_argument("--out", type=Path, default=Path("docking_inputs"))
    ap.add_argument("--copa_center_pos", type=int, default=777)
    args = ap.parse_args()

    repo = args.repo.resolve()
    dhhc12_fasta = (repo / args.dhhc12_fasta).resolve()
    tmrs_gff3 = (repo / args.tmrs_gff3).resolve()
    copa_fasta = (repo / args.copa_fasta).resolve()
    out_dir = (repo / args.out).resolve()

    if not dhhc12_fasta.exists():
        raise FileNotFoundError(dhhc12_fasta)
    if not tmrs_gff3.exists():
        raise FileNotFoundError(tmrs_gff3)
    if not copa_fasta.exists():
        raise FileNotFoundError(copa_fasta)

    prepare_dhhc12_cyto_concat(dhhc12_fasta, tmrs_gff3, out_dir)
    copa_peptides_around_t777(copa_fasta, out_dir, center_pos=args.copa_center_pos)


if __name__ == "__main__":
    main()


