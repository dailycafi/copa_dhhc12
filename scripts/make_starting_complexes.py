#!/usr/bin/env python3
"""
Make starting receptor+peptide complex PDBs for FlexPepDock.

FlexPepDock refinement works best when the peptide starts near the receptor surface.
This script places a peptide (WT or pT) around the receptor center-of-mass with random
orientation, generating N starting complexes.

Inputs:
  - receptor PDB (can be multi-chain; will be kept as-is)
  - peptide PDB (single-chain; will be assigned to a chosen chain ID, default 'X')

Outputs:
  - out_dir/*.pdb (one per replicate)
"""

from __future__ import annotations

import argparse
import math
import random
from pathlib import Path

from Bio.PDB import PDBIO, PDBParser
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure


def _iter_atoms(struct) -> list[Atom]:
    atoms: list[Atom] = []
    for a in struct.get_atoms():
        if a.element == "H":
            continue
        atoms.append(a)
    return atoms


def _com(struct) -> tuple[float, float, float]:
    atoms = _iter_atoms(struct)
    if not atoms:
        raise ValueError("No atoms found for COM calculation")
    sx = sy = sz = 0.0
    for a in atoms:
        x, y, z = a.coord
        sx += float(x)
        sy += float(y)
        sz += float(z)
    n = float(len(atoms))
    return (sx / n, sy / n, sz / n)


def _rand_unit_vec(rng: random.Random) -> tuple[float, float, float]:
    # Marsaglia method
    while True:
        x1 = rng.uniform(-1.0, 1.0)
        x2 = rng.uniform(-1.0, 1.0)
        s = x1 * x1 + x2 * x2
        if s >= 1.0 or s == 0.0:
            continue
        z = 1.0 - 2.0 * s
        f = 2.0 * math.sqrt(1.0 - s)
        x = x1 * f
        y = x2 * f
        return (x, y, z)


def _rand_rot_matrix(rng: random.Random) -> list[list[float]]:
    # Uniform random rotation using random quaternion
    u1 = rng.random()
    u2 = rng.random()
    u3 = rng.random()
    q1 = math.sqrt(1 - u1) * math.sin(2 * math.pi * u2)
    q2 = math.sqrt(1 - u1) * math.cos(2 * math.pi * u2)
    q3 = math.sqrt(u1) * math.sin(2 * math.pi * u3)
    q4 = math.sqrt(u1) * math.cos(2 * math.pi * u3)
    # rotation matrix
    return [
        [1 - 2 * (q3 * q3 + q4 * q4), 2 * (q2 * q3 - q1 * q4), 2 * (q2 * q4 + q1 * q3)],
        [2 * (q2 * q3 + q1 * q4), 1 - 2 * (q2 * q2 + q4 * q4), 2 * (q3 * q4 - q1 * q2)],
        [2 * (q2 * q4 - q1 * q3), 2 * (q3 * q4 + q1 * q2), 1 - 2 * (q2 * q2 + q3 * q3)],
    ]


def _apply_rt(atom: Atom, R: list[list[float]], t: tuple[float, float, float], about: tuple[float, float, float]) -> None:
    x, y, z = atom.coord
    ax, ay, az = about
    x -= ax
    y -= ay
    z -= az
    rx = R[0][0] * x + R[0][1] * y + R[0][2] * z
    ry = R[1][0] * x + R[1][1] * y + R[1][2] * z
    rz = R[2][0] * x + R[2][1] * y + R[2][2] * z
    atom.coord[0] = rx + ax + t[0]
    atom.coord[1] = ry + ay + t[1]
    atom.coord[2] = rz + az + t[2]


def _copy_residue(res: Residue, new_resnum: int) -> Residue:
    new_res = Residue((" ", new_resnum, " "), res.resname, res.segid)
    for a in res.get_atoms():
        if a.altloc not in (" ", "A"):
            continue
        new_atom = Atom(
            name=a.name,
            coord=a.coord.copy(),
            bfactor=float(a.bfactor),
            occupancy=float(a.occupancy),
            altloc=a.altloc,
            fullname=a.fullname,
            serial_number=0,
            element=a.element,
        )
        new_res.add(new_atom)
    return new_res


def load_structure(pdb: Path, name: str) -> Structure:
    parser = PDBParser(QUIET=True)
    return parser.get_structure(name, pdb.as_posix())


def save_structure(struct: Structure, out_pdb: Path) -> None:
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(struct)
    io.save(out_pdb.as_posix())


def make_complexes(
    receptor_pdb: Path,
    peptide_pdb: Path,
    out_dir: Path,
    n: int,
    radius: float,
    seed: int,
    peptide_chain_id: str,
) -> list[Path]:
    rec = load_structure(receptor_pdb, "receptor")
    pep = load_structure(peptide_pdb, "peptide")

    rec_com = _com(rec)
    pep_com = _com(pep)

    # Expect single chain peptide.
    pep_model = next(pep.get_models())
    pep_chain = next(pep_model.get_chains())
    pep_residues = [r for r in pep_chain.get_residues() if r.id[0] == " "]
    if not pep_residues:
        raise ValueError(f"Peptide PDB has no standard residues: {peptide_pdb}")

    # Receptor chains (may be multiple)
    rec_model = next(rec.get_models())
    rec_chains = list(rec_model.get_chains())
    rec_chain_ids = {c.id for c in rec_chains}
    if peptide_chain_id in rec_chain_ids:
        raise ValueError(f"peptide_chain_id '{peptide_chain_id}' conflicts with receptor chain IDs {sorted(rec_chain_ids)}")

    rng = random.Random(seed)
    out_paths: list[Path] = []

    for i in range(1, n + 1):
        # Copy receptor as-is into new structure
        out = Structure("complex")
        out_model = Model(0)
        out.add(out_model)
        for c in rec_chains:
            new_c = Chain(c.id)
            out_model.add(new_c)
            for r in c.get_residues():
                if r.id[0] != " ":
                    continue
                new_r = _copy_residue(r, new_resnum=int(r.id[1]))
                new_c.add(new_r)

        # Copy peptide into chain peptide_chain_id, renumber 1..N
        pep_c = Chain(peptide_chain_id)
        out_model.add(pep_c)
        for j, r in enumerate(pep_residues, start=1):
            pep_c.add(_copy_residue(r, new_resnum=j))

        # Random rotation and placement at distance ~radius from receptor COM
        R = _rand_rot_matrix(rng)
        direction = _rand_unit_vec(rng)
        t = (rec_com[0] + direction[0] * radius - pep_com[0],
             rec_com[1] + direction[1] * radius - pep_com[1],
             rec_com[2] + direction[2] * radius - pep_com[2])

        # Apply RT to peptide atoms in-place inside out structure
        for a in pep_c.get_atoms():
            _apply_rt(a, R, t, about=pep_com)

        tag = peptide_pdb.stem
        out_pdb = out_dir / f"{tag}.start{i:03d}.pdb"
        save_structure(out, out_pdb)
        out_paths.append(out_pdb)

    return out_paths


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--receptor_pdb", type=Path, required=True)
    ap.add_argument("--peptide_pdb", type=Path, required=True)
    ap.add_argument("--out_dir", type=Path, default=Path("docking_runs/starting_complexes"))
    ap.add_argument("--n", type=int, default=20)
    ap.add_argument("--radius", type=float, default=25.0, help="initial peptide COM distance from receptor COM (Å)")
    ap.add_argument("--seed", type=int, default=777)
    ap.add_argument("--peptide_chain_id", type=str, default="X")
    args = ap.parse_args()

    repo = args.repo.resolve()
    receptor_pdb = (repo / args.receptor_pdb).resolve()
    peptide_pdb = (repo / args.peptide_pdb).resolve()
    out_dir = (repo / args.out_dir).resolve()

    if not receptor_pdb.exists():
        raise FileNotFoundError(receptor_pdb)
    if not peptide_pdb.exists():
        raise FileNotFoundError(peptide_pdb)

    out_paths = make_complexes(
        receptor_pdb=receptor_pdb,
        peptide_pdb=peptide_pdb,
        out_dir=out_dir,
        n=args.n,
        radius=args.radius,
        seed=args.seed,
        peptide_chain_id=args.peptide_chain_id,
    )
    print(f"[OK] wrote {len(out_paths)} starting complexes to {out_dir}")


if __name__ == "__main__":
    main()


