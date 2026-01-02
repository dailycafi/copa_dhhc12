#!/usr/bin/env python3
"""
Pick top-scoring decoy PDBs (by I_sc) from FlexPepDock scorefiles and copy them to a folder for visualization.

Assumptions (matches this repo's runner):
  - scorefiles are Rosetta .sc files with SCORE lines and a 'description' column
  - decoy PDBs are written under:
      <decoy_root>/<start_stem>/<description>.pdb
    where <start_stem> == the starting PDB stem (used as folder name in run_flexpepdock_batch.py)
"""

from __future__ import annotations

import argparse
import shutil
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Decoy:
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


def load_decoys(score_dir: Path) -> list[Decoy]:
    decoys: list[Decoy] = []
    for sc in sorted(score_dir.glob("*.sc")):
        start_stem = sc.stem  # matches folder name under decoy_root in our runner
        rows = parse_scorefile(sc)
        for r in rows:
            if "description" not in r:
                continue
            if "I_sc" not in r:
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
            decoys.append(
                Decoy(
                    start_stem=start_stem,
                    description=r["description"],
                    I_sc=isc,
                    total_score=ts,
                )
            )
    return decoys


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--score_dir", type=Path, required=True)
    ap.add_argument("--decoy_root", type=Path, required=True, help="Directory containing per-start decoy folders")
    ap.add_argument("--out_dir", type=Path, required=True)
    ap.add_argument("--topn", type=int, default=10)
    ap.add_argument("--sort_key", type=str, default="I_sc", choices=["I_sc", "total_score"])
    args = ap.parse_args()

    score_dir = args.score_dir.resolve()
    decoy_root = args.decoy_root.resolve()
    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    decoys = load_decoys(score_dir)
    if not decoys:
        raise FileNotFoundError(f"No decoys parsed from {score_dir}/*.sc (need I_sc column).")

    def sort_val(d: Decoy) -> float:
        if args.sort_key == "I_sc":
            return d.I_sc
        # total_score fallback
        return d.total_score if d.total_score is not None else float("inf")

    best = sorted(decoys, key=sort_val)[: max(1, args.topn)]

    manifest = out_dir / "picked.tsv"
    with manifest.open("w", encoding="utf-8") as f:
        f.write("rank\tstart_stem\tdescription\tI_sc\ttotal_score\tsrc_pdb\tdst_pdb\n")
        for i, d in enumerate(best, start=1):
            src = decoy_root / d.start_stem / f"{d.description}.pdb"
            if not src.exists():
                # Some Rosetta builds write output with different naming; keep going but record missing.
                dst = out_dir / f"{i:03d}_{d.description}.pdb"
                f.write(f"{i}\t{d.start_stem}\t{d.description}\t{d.I_sc}\t{d.total_score}\t{src}\t{dst}\n")
                continue
            dst = out_dir / f"{i:03d}_{d.description}.pdb"
            shutil.copy2(src, dst)
            f.write(f"{i}\t{d.start_stem}\t{d.description}\t{d.I_sc}\t{d.total_score}\t{src}\t{dst}\n")

    print(f"[OK] picked top {len(best)} decoys -> {out_dir}")
    print(f"[OK] manifest: {manifest}")
    print("[INFO] sort:", args.sort_key, "(lower is better)")


if __name__ == "__main__":
    main()


