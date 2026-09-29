"""Ligand and Pose dataclasses, plus reader entry points."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Ligand:
    """One ligand: per-atom properties, the db2 conformer hierarchy, and mol2 metadata."""
    name: str
    atom_name: np.ndarray   # (N,)
    sybyl: np.ndarray       # (N,)
    vdwtype: np.ndarray     # (N,) int — Fortran 1-indexed
    charge: np.ndarray      # (N,) float
    polsolv: np.ndarray     # (N,) float — per-atom polar solvation (db2 sign)
    apolsolv: np.ndarray    # (N,) float — per-atom apolar solvation (db2 sign)

    # --- conformer hierarchy (db2 R/X/C/S records) ---
    # Present when read_db2 parses the full hierarchy; See db2type.f
    match_xyz: np.ndarray | None = None    # (L, 3) rigid-fragment heavy-atom
                                           #   match spheres (R records = tcorr)
    match_color: np.ndarray | None = None  # (L,) int match-sphere colors (tcolor)
    coord_xyz: np.ndarray | None = None    # (Ncoord, 3) all X-record coords
    coord_atom: np.ndarray | None = None   # (Ncoord,) 0-based atom index per coord
    conf_coord: np.ndarray | None = None   # (Nconf, 2) 0-based [start, end) into coords
    set_conf: np.ndarray | None = None     # (Nset, maxlen) 0-based conf ids, -1 pad
    set_conf_len: np.ndarray | None = None # (Nset,) confs per set
    set_broken: np.ndarray | None = None   # (Nset,) intra-ligand clash flag 0/1 (db2 `broken`)
    set_total_strain: np.ndarray | None = None  # (Nset,) reported tStrain (OUTDOCK)
    set_max_strain: np.ndarray | None = None     # (Nset,) reported mStrain (OUTDOCK)
    total_heavy_atoms: int | None = None   # count of vdwtype not in {6, 7}

    # --- molecule metadata + bonds (db2 M/B records) ---
    # Populated by read_db2 for the docking path; needed only to write a mol2
    # matching DOCK's mol2write.f. Each string field is stored at its Fortran
    # declared length (trailing/leading blanks preserved) so the writer can
    # reproduce DOCK's fixed-format column layout byte-for-byte. See db2type.f
    # for the declared lengths and ligand/mol2.py:write_poses_mol2.
    protonation: str | None = None         # M1 protcod (declared len 9)
    smiles: str | None = None              # M3 smiles  (declared len 78)
    long_name: str | None = None           # M4 molname (declared len 78)
    arbitrary: tuple = ()                   # M5.. arbitrary lines (each len 78)
    total_charge: float | None = None      # M2 net formal charge
    bond_start: np.ndarray | None = None   # (Nbond,) 1-based atom index
    bond_end: np.ndarray | None = None     # (Nbond,) 1-based atom index
    bond_type: np.ndarray | None = None    # (Nbond,) SYBYL bond type str (1/2/am/ar)


@dataclass(frozen=True)
class Pose:
    """One pose parsed from a ``poses.mol2``: coordinates + the header's scores."""
    name: str
    atom_name: np.ndarray   # (N,)
    xyz: np.ndarray         # (N, 3)
    reported: dict          # component scores from the mol2 comment block


__all__ = ["Ligand", "Pose"]
