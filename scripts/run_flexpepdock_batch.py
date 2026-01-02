#!/usr/bin/env python3
"""
Run Rosetta FlexPepDocking on a batch of starting complex PDBs.

This is intentionally simple: it builds a command per input PDB and runs them sequentially,
writing scorefiles that you can later summarize/compare (WT vs pT).
"""

from __future__ import annotations

import argparse
import os
import shlex
import subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

def infer_chain_ids_from_pdb(pdb: Path) -> list[str]:
    """
    Fast chain-id inference without heavy parsing:
    read ATOM/HETATM lines and collect chain ID (column 22 in PDB, 1-based).
    Keeps first-seen order.
    """
    seen: set[str] = set()
    order: list[str] = []
    for ln in pdb.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not (ln.startswith("ATOM") or ln.startswith("HETATM")):
            continue
        if len(ln) < 22:
            continue
        ch = ln[21].strip()
        if not ch:
            continue
        if ch in seen:
            continue
        seen.add(ch)
        order.append(ch)
    return order


def run_one(
    flexpepdock_bin: Path,
    rosetta_db: Path,
    start_pdb: Path,
    out_dir: Path,
    scorefile: Path,
    nstruct: int,
    peptide_chain: str,
    receptor_chain: str | None,
    extra_flags: list[str],
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    scorefile.parent.mkdir(parents=True, exist_ok=True)

    cmd = [
        flexpepdock_bin.as_posix(),
        "-database",
        rosetta_db.as_posix(),
        "-in:file:s",
        start_pdb.as_posix(),
        "-out:path:pdb",
        out_dir.as_posix(),
        "-out:file:scorefile",
        scorefile.as_posix(),
        "-nstruct",
        str(nstruct),
        "-pep_refine",
        "-flexPepDocking:peptide_chain",
        peptide_chain,
    ]

    # IMPORTANT:
    # If your receptor is multi-chain (e.g., A/B/C cytosolic segments), you MUST tell FlexPepDock
    # which chains are receptor, otherwise it may assume only the first chain is receptor and crash
    # during FoldTree setup.
    if receptor_chain:
        cmd += ["-flexPepDocking:receptor_chain", receptor_chain]

    cmd += [
        "-use_input_sc",
        "-ex1",
        "-ex2aro",
        "-overwrite",
    ] + extra_flags

    print("[RUN]", " ".join(shlex.quote(x) for x in cmd))
    subprocess.run(cmd, check=True)

def _default_jobs() -> int:
    # Subprocess-based parallelism: use threads to launch independent Rosetta processes.
    # Default to "all cores minus one", but at least 1.
    n = os.cpu_count() or 1
    return max(1, n - 1)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--flexpepdock_bin", type=Path, required=True, help="Rosetta FlexPepDocking binary")
    ap.add_argument("--rosetta_db", type=Path, required=True, help="Rosetta database directory")
    ap.add_argument("--start_dir", type=Path, required=True, help="Directory containing starting complex PDBs")
    ap.add_argument("--glob", type=str, default="*.pdb", help="Which starting PDBs to run")
    ap.add_argument(
        "--max_starts",
        type=int,
        default=0,
        help="If >0, only run the first N starting PDBs after sorting (quick trend mode).",
    )
    ap.add_argument("--out_dir", type=Path, default=Path("docking_runs/flexpepdock_decoys"))
    ap.add_argument("--score_dir", type=Path, default=Path("docking_runs/scorefiles"))
    ap.add_argument("--nstruct", type=int, default=50)
    ap.add_argument("--peptide_chain", type=str, default="X")
    ap.add_argument(
        "--receptor_chain",
        type=str,
        default="",
        help="Explicit receptor chain IDs, e.g. 'ABC'. If empty, inferred as all non-peptide chains in the PDB.",
    )
    ap.add_argument(
        "--jobs",
        type=int,
        default=_default_jobs(),
        help="How many starting structures to run in parallel (each launches a separate Rosetta process).",
    )
    ap.add_argument(
        "--extra_flags",
        type=str,
        default="",
        help='Extra flags string appended verbatim, e.g. "--min_receptor_bb true"',
    )
    args = ap.parse_args()

    repo = args.repo.resolve()
    flexpepdock_bin = Path(args.flexpepdock_bin).expanduser().resolve()
    rosetta_db = Path(args.rosetta_db).expanduser().resolve()
    start_dir = (repo / args.start_dir).resolve()
    out_dir = (repo / args.out_dir).resolve()
    score_dir = (repo / args.score_dir).resolve()

    if not flexpepdock_bin.exists():
        raise FileNotFoundError(flexpepdock_bin)
    if not rosetta_db.exists():
        raise FileNotFoundError(rosetta_db)
    if not start_dir.exists():
        raise FileNotFoundError(start_dir)

    starts = sorted(start_dir.glob(args.glob))
    if not starts:
        raise FileNotFoundError(f"No start PDBs matching {args.glob} under {start_dir}")
    if args.max_starts and args.max_starts > 0:
        starts = starts[: args.max_starts]

    extra_flags = shlex.split(args.extra_flags) if args.extra_flags.strip() else []

    jobs = max(1, int(args.jobs))
    print(f"[INFO] starts={len(starts)}; nstruct={args.nstruct}; parallel_jobs={jobs}")

    def submit_one(start_pdb: Path) -> tuple[str, Path]:
        stem = start_pdb.stem
        scorefile = score_dir / f"{stem}.sc"
        receptor_chain = args.receptor_chain.strip()
        if not receptor_chain:
            chains = infer_chain_ids_from_pdb(start_pdb)
            receptor_chain = "".join([c for c in chains if c != args.peptide_chain])
            if not receptor_chain:
                raise ValueError(
                    f"Could not infer receptor_chain from {start_pdb.name}. "
                    f"Found chains={chains}, peptide_chain={args.peptide_chain!r}"
                )
        run_one(
            flexpepdock_bin=flexpepdock_bin,
            rosetta_db=rosetta_db,
            start_pdb=start_pdb,
            out_dir=out_dir / stem,
            scorefile=scorefile,
            nstruct=args.nstruct,
            peptide_chain=args.peptide_chain,
            receptor_chain=receptor_chain,
            extra_flags=extra_flags,
        )
        return stem, scorefile

    # ThreadPool is appropriate because work is done in subprocesses.
    failures: list[tuple[Path, str]] = []
    with ThreadPoolExecutor(max_workers=jobs) as ex:
        fut_map = {ex.submit(submit_one, p): p for p in starts}
        for fut in as_completed(fut_map):
            p = fut_map[fut]
            try:
                stem, scorefile = fut.result()
                print(f"[OK] {stem} -> {scorefile}")
            except Exception as e:
                failures.append((p, repr(e)))
                print(f"[FAIL] {p.name}: {e}")

    if failures:
        msg = "\n".join([f"- {p.name}: {err}" for p, err in failures])
        raise RuntimeError(f"{len(failures)} jobs failed:\n{msg}")

    print(f"[OK] ran {len(starts)} starting structures")
    print(f"[OK] scorefiles: {score_dir}")
    print(f"[OK] decoys   : {out_dir}")


if __name__ == "__main__":
    main()


