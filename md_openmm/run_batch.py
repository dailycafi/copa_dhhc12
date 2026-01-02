#!/usr/bin/env python3
"""
Batch runner for WT vs pT MD on GPU machine.

Selects N complexes per group from gpu_handoff/md_inputs/{WT,pT} and runs
replicas per complex using run_md.py.
"""

from __future__ import annotations

import argparse
import re
import subprocess
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Pick:
    pdb: Path
    start_id: str


def parse_start_id(name: str) -> str:
    # filenames contain "...startXYZ_....pdb" or "...startXYZ...."
    m = re.search(r"(start\\d+)", name)
    return m.group(1) if m else "unknown"


def pick_complexes(dir_path: Path, n: int) -> list[Pick]:
    pdbs = sorted([p for p in dir_path.glob("*.pdb") if p.is_file()])
    # Prefer different start IDs to reduce bias
    seen = set()
    picks: list[Pick] = []
    for p in pdbs:
        sid = parse_start_id(p.name)
        if sid in seen:
            continue
        seen.add(sid)
        picks.append(Pick(pdb=p, start_id=sid))
        if len(picks) >= n:
            break
    if len(picks) < n:
        # fallback: allow duplicates
        for p in pdbs:
            if any(x.pdb == p for x in picks):
                continue
            picks.append(Pick(pdb=p, start_id=parse_start_id(p.name)))
            if len(picks) >= n:
                break
    if not picks:
        raise FileNotFoundError(f"No PDBs found in {dir_path}")
    return picks[:n]


def run_one(input_pdb: Path, out_dir: Path, seed: int, temperature: float, prod_ns: float, equil_ns: float,
            timestep_fs: float, report_interval_ps: float, checkpoint_interval_ps: float) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        "python",
        "md_openmm/run_md.py",
        "--input_pdb",
        input_pdb.as_posix(),
        "--out_dir",
        out_dir.as_posix(),
        "--seed",
        str(seed),
        "--temperature",
        str(temperature),
        "--prod_ns",
        str(prod_ns),
        "--equil_ns",
        str(equil_ns),
        "--timestep_fs",
        str(timestep_fs),
        "--report_interval_ps",
        str(report_interval_ps),
        "--checkpoint_interval_ps",
        str(checkpoint_interval_ps),
    ]
    print("[RUN]", " ".join(cmd))
    subprocess.run(cmd, check=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--handoff_dir", type=Path, required=True)
    ap.add_argument("--out_dir", type=Path, default=Path("md_runs"))
    ap.add_argument("--n_complexes_per_group", type=int, default=2)
    ap.add_argument("--replicas", type=int, default=3)
    ap.add_argument("--prod_ns", type=float, default=200.0)
    ap.add_argument("--equil_ns", type=float, default=1.0)
    ap.add_argument("--temperature", type=float, default=300.0)
    ap.add_argument("--friction", type=float, default=1.0)  # reserved for future
    ap.add_argument("--timestep_fs", type=float, default=4.0)
    ap.add_argument("--report_interval_ps", type=float, default=100.0)
    ap.add_argument("--checkpoint_interval_ps", type=float, default=1000.0)
    args = ap.parse_args()

    handoff = args.handoff_dir.resolve()
    wt_dir = handoff / "md_inputs" / "WT"
    pt_dir = handoff / "md_inputs" / "pT"
    out = args.out_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)

    wt_picks = pick_complexes(wt_dir, args.n_complexes_per_group)
    pt_picks = pick_complexes(pt_dir, args.n_complexes_per_group)

    print("[INFO] WT picks:", [p.pdb.name for p in wt_picks])
    print("[INFO] pT picks:", [p.pdb.name for p in pt_picks])

    # Run sequentially (simple & robust); parallelization can be done via GNU parallel / job scheduler on your GPU box.
    for group, picks in [("WT", wt_picks), ("pT", pt_picks)]:
        for idx, p in enumerate(picks, start=1):
            complex_id = f"{group}_complex{idx:02d}_{p.start_id}"
            for rep in range(1, args.replicas + 1):
                seed = 1000 * idx + rep
                out_dir = out / group / complex_id / f"rep{rep:02d}"
                run_one(
                    input_pdb=p.pdb,
                    out_dir=out_dir,
                    seed=seed,
                    temperature=args.temperature,
                    prod_ns=args.prod_ns,
                    equil_ns=args.equil_ns,
                    timestep_fs=args.timestep_fs,
                    report_interval_ps=args.report_interval_ps,
                    checkpoint_interval_ps=args.checkpoint_interval_ps,
                )


if __name__ == "__main__":
    main()


