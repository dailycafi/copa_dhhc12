#!/usr/bin/env python3
"""
Build 3D peptide PDBs for COPA around T777, including a true phosphorylated threonine (TPO).

Strategy:
  1) Use PyMOL (installed at /opt/homebrew/bin/pymol in this machine) to "fab" the WT peptide
     into an initial extended 3D conformation.
  2) For the pT peptide: edit the center Thr residue into TPO by adding phosphate atoms
     (P, O1P, O2P, O3P) with reasonable idealized geometry, and renaming resname to TPO.

Outputs:
  docking_inputs/copa/peptides_pdb/
    - COPA_T777_WT_pep15_770-784.pdb
    - COPA_pT777_pep15_770-784.pdb
    - (same for pep21, pep31)

Notes:
  - This builds a chemically explicit phosphate group (heavy atoms only). You should still
    relax/refine the peptide (and receptor) in your docking workflow.
  - We keep the residue numbering in the peptide PDB as 1..N; the filename carries the
    original COPA coordinates (e.g., 770-784) and the center is always position (N+1)//2.
"""

from __future__ import annotations

import argparse
import math
import subprocess
from dataclasses import dataclass
from pathlib import Path

from Bio.PDB import PDBIO, PDBParser
from Bio.PDB.Atom import Atom


@dataclass(frozen=True)
class PepRecord:
    name: str
    start: int
    end: int
    length: int
    center_pos: int
    seq: str

    @property
    def center_in_pep(self) -> int:
        # 1-based index of center residue within the peptide
        return (self.length + 1) // 2


def parse_peptides_tsv(path: Path) -> list[PepRecord]:
    lines = [ln.rstrip("\n") for ln in path.open("r", encoding="utf-8") if ln.strip()]
    if not lines or not lines[0].startswith("name\t"):
        raise ValueError(f"Bad peptide TSV header: {path}")
    out: list[PepRecord] = []
    for ln in lines[1:]:
        cols = ln.split("\t")
        if len(cols) != 6:
            continue
        name, start, end, length, center_pos, seq = cols
        out.append(
            PepRecord(
                name=name,
                start=int(start),
                end=int(end),
                length=int(length),
                center_pos=int(center_pos),
                seq=seq.strip().upper(),
            )
        )
    return out


def run_pymol_fab(seq: str, out_pdb: Path, pymol_bin: Path) -> None:
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    # Build peptide as object "pep" and save.
    cmd = (
        f"fab {seq}, pep; "
        f"remove solvent; "
        f"h_add pep; "
        f"save {out_pdb.as_posix()}, pep; "
        f"quit"
    )
    subprocess.run([pymol_bin.as_posix(), "-cq", "-d", cmd], check=True)


def _norm(v):
    x, y, z = v
    n = math.sqrt(x * x + y * y + z * z)
    if n == 0:
        raise ValueError("Zero-length vector")
    return (x / n, y / n, z / n)


def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _mul(v, s: float):
    return (v[0] * s, v[1] * s, v[2] * s)


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def add_phosphate_as_tpo(pdb_in: Path, pdb_out: Path, center_residue_index_1based: int) -> None:
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("pep", pdb_in.as_posix())

    # Expect single model, single chain.
    model = next(struct.get_models())
    chain = next(model.get_chains())

    # Residues are 1..N in PyMOL fab output (usually).
    residues = [r for r in chain.get_residues() if r.id[0] == " "]
    if center_residue_index_1based < 1 or center_residue_index_1based > len(residues):
        raise ValueError(f"Center residue index {center_residue_index_1based} out of range (1..{len(residues)})")
    res = residues[center_residue_index_1based - 1]

    if res.resname.strip() not in {"THR", "T"}:
        # Still allow, but this is likely a bug.
        raise ValueError(f"Center residue is {res.resname}, expected THR at position {center_residue_index_1based}")

    for atom_name in ("CB", "OG1", "CA"):
        if atom_name not in res:
            raise ValueError(f"Missing atom {atom_name} in center THR; cannot phosphorylate.")

    cb = res["CB"].coord
    og = res["OG1"].coord
    ca = res["CA"].coord

    # Direction from OG1 -> P roughly continues OG1 away from CB.
    axis = _norm(_sub(og, cb))  # CB->OG1 direction
    # Build an orthonormal basis around axis.
    u_try = _sub(ca, og)
    # Remove component along axis to avoid near-collinearity.
    u_proj = _mul(axis, _dot(u_try, axis))
    u = _sub(u_try, u_proj)
    # If degenerate, pick an arbitrary perpendicular vector.
    if math.isclose(_dot(u, u), 0.0, abs_tol=1e-6):
        u = _cross(axis, (1.0, 0.0, 0.0))
        if math.isclose(_dot(u, u), 0.0, abs_tol=1e-6):
            u = _cross(axis, (0.0, 1.0, 0.0))
    e1 = _norm(u)
    e2 = _norm(_cross(axis, e1))

    # Place phosphorus.
    bond_og_p = 1.60
    P = _add(og, _mul(axis, bond_og_p))

    # Place three phosphate oxygens around P, roughly tetrahedral.
    bond_p_o = 1.52
    theta = math.radians(70.5)  # angle from axis so that angle to P-OG1 is ~109.5
    cth, sth = math.cos(theta), math.sin(theta)

    def o_dir(phi_deg: float):
        phi = math.radians(phi_deg)
        radial = _add(_mul(e1, math.cos(phi)), _mul(e2, math.sin(phi)))
        return _norm(_add(_mul(axis, cth), _mul(radial, sth)))

    O1P = _add(P, _mul(o_dir(0.0), bond_p_o))
    O2P = _add(P, _mul(o_dir(120.0), bond_p_o))
    O3P = _add(P, _mul(o_dir(240.0), bond_p_o))

    # Rename residue to TPO and add atoms.
    res.resname = "TPO"

    # Remove OG1 hydrogen if PyMOL added it (commonly "HG1"); phosphate ester shouldn't have it.
    for hname in ("HG1", "HOG1"):
        if hname in res:
            res.detach_child(hname)

    def add_atom(name: str, coord, element: str):
        if name in res:
            res.detach_child(name)
        atom = Atom(
            name=name,
            coord=coord,
            bfactor=20.0,
            occupancy=1.0,
            altloc=" ",
            fullname=f"{name:>4}",
            serial_number=0,
            element=element,
        )
        res.add(atom)

    add_atom("P", P, "P")
    add_atom("O1P", O1P, "O")
    add_atom("O2P", O2P, "O")
    add_atom("O3P", O3P, "O")

    pdb_out.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(struct)
    io.save(pdb_out.as_posix())


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--peptides_tsv", type=Path, default=Path("docking_inputs/copa/COPA_T777_peptides.tsv"))
    ap.add_argument("--out_dir", type=Path, default=Path("docking_inputs/copa/peptides_pdb"))
    ap.add_argument("--pymol", type=Path, default=Path("/opt/homebrew/bin/pymol"))
    args = ap.parse_args()

    repo = args.repo.resolve()
    peptides_tsv = (repo / args.peptides_tsv).resolve()
    out_dir = (repo / args.out_dir).resolve()
    pymol_bin = args.pymol.resolve()

    if not peptides_tsv.exists():
        raise FileNotFoundError(peptides_tsv)
    if not pymol_bin.exists():
        raise FileNotFoundError(pymol_bin)

    recs = parse_peptides_tsv(peptides_tsv)

    # We only need WT records as inputs for building; pT is derived by editing center residue.
    wt = [r for r in recs if "_WT_" in r.name]
    if not wt:
        raise ValueError("No WT peptide records found in TSV.")

    for r in wt:
        # filename safe
        tag = r.name.split("|")[0].replace(":", "_")
        coord = f"{r.start}-{r.end}"
        wt_pdb = out_dir / f"{tag}_{coord}.pdb"
        pt_pdb = out_dir / f"{tag.replace('WT','pT777')}_{coord}.pdb"

        run_pymol_fab(r.seq, wt_pdb, pymol_bin)
        # Ensure center residue really is T in the peptide sequence.
        if r.seq[r.center_in_pep - 1] != "T":
            raise ValueError(f"Expected center residue to be T, got {r.seq[r.center_in_pep - 1]} for {r.name}")
        add_phosphate_as_tpo(wt_pdb, pt_pdb, center_residue_index_1based=r.center_in_pep)

        print(f"[OK] WT  {wt_pdb}")
        print(f"[OK] pT  {pt_pdb}  (center residue {r.center_in_pep} renamed to TPO + phosphate atoms added)")


if __name__ == "__main__":
    main()


