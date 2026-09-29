"""Per-(ligand, grids) precomputed lookup tables for the @njit scoring kernels.

The kernels' inner loops used to walk ``coord_atom[a] -> vdwtype[coord] -> sqrt_a``:
three dependent loads per operand, per atom, per conformer, per orientation. Every
one of those chains is loop-invariant across orientations, so they are hoisted
here into flat arrays indexed by coordinate position and built once per (ligand, dockfiles) pair.

Lives in its own module so ``dock.py`` and ``minimize.py`` can both import it.
``grid_limits`` moved here from ``dock.py`` for the same reason.
"""
from __future__ import annotations

from typing import NamedTuple

import numpy as np

from ..grids import Dockfiles
from ..ligand import Ligand


def grid_limits(dockfiles: Dockfiles) -> tuple[np.ndarray, np.ndarray]:
    """Overall scoring-box min/max (grid_reader.f:og_precomputelimits).

    Intersection of the vdw, solvation, and phi grid boxes.
    """
    phi, vdw, solv = dockfiles.phi, dockfiles.vdw, dockfiles.solv
    phi_offset = (phi.grid_size + 1) / 2.0
    phi_min = (1.0 - phi_offset) / phi.pts_per_angstrom + phi.center
    phi_max = (phi.grid_size - 1 - phi_offset) / phi.pts_per_angstrom + phi.center
    vdw_min = np.asarray(vdw.origin, dtype=np.float64)
    vdw_max = np.asarray(vdw.n_points, dtype=np.float64) * vdw.spacing + vdw_min
    sol_max = np.asarray(solv.max_corner, dtype=np.float64) / solv.pts_per_angstrom
    sol_min = (np.asarray(solv.max_corner, dtype=np.float64)
               - np.asarray(solv.n_points_minus_1, dtype=np.float64)) / solv.pts_per_angstrom
    box_min = np.maximum(np.maximum(vdw_min, sol_min), phi_min)
    box_max = np.minimum(np.minimum(vdw_max, sol_max), phi_max)
    return box_min, box_max


class ScoreTables(NamedTuple):
    """Position-aligned scoring tables + the scoring box, for one (lig, dockfiles).

    Every ``pos_*`` array is indexed by *coordinate position* (0..Ncoord-1, the
    index space of ``lig.coord_xyz`` and ``lig.conf_coord``), NOT by atom index —
    note Ncoord > Natom, since coords are per-(atom, conformer). Immutable and
    reusable across every orientation and every ``minimize()`` call for that
    (ligand, grids) pair.
    """
    coord_xyz: np.ndarray     # (Ncoord, 3) f64 C
    conf_coord: np.ndarray    # (Nconf, 2)  i64 C — 0-based [start, end)
    pos_charge: np.ndarray    # (Ncoord,) f64   charge[coord_atom]
    pos_polar: np.ndarray     # (Ncoord,) f64   -polsolv[coord_atom]   (sign folded)
    pos_apolar: np.ndarray    # (Ncoord,) f64   -apolsolv[coord_atom]  (sign folded)
    pos_sqrt_a: np.ndarray    # (Ncoord,) f64   sqrt_a[vdwtype[coord_atom] - 1]
    pos_sqrt_b: np.ndarray    # (Ncoord,) f64   sqrt_b[vdwtype[coord_atom] - 1]
    pos_use_hydrogen: np.ndarray  # (Ncoord,) bool  has_hydrogen & vdwtype in {6, 7}
    box_min: np.ndarray       # (3,) f64
    box_max: np.ndarray       # (3,) f64
    # folded grid affines: the kernels evaluate `p*scale + affine` instead of
    # `(p - origin)*scale [+ offset]`, one FMA per axis (see _kernels._phi_at).
    phi_affine: np.ndarray    # (3,) f64  index_offset - center*pts_per_angstrom
    vdw_affine: np.ndarray    # (3,) f64  -origin*pts_per_angstrom
    vdw_xn_max: np.ndarray    # (3,) f64  (n_points-2) + 0.999999 — _vdw_at's xn ceiling


def build_score_tables(lig: Ligand, dockfiles: Dockfiles) -> ScoreTables:
    """Build the per-(ligand, grids) scoring tables. Cheap: O(Ncoord)."""
    if lig.coord_atom is None or lig.conf_coord is None:
        raise ValueError("ligand has no conformer hierarchy; read_db2 must parse "
                         "R/X/C/S records")
    coord_atom = np.ascontiguousarray(lig.coord_atom, dtype=np.int64)          # coord -> atom
    vdwtypes = np.ascontiguousarray(lig.vdwtype, dtype=np.int64)[coord_atom]   # 1-based type id
    vdwtype0 = vdwtypes - 1
    box_min, box_max = grid_limits(dockfiles)

    phi, vdw = dockfiles.phi, dockfiles.vdw
    phi_affine = phi.index_offset - np.asarray(phi.center, dtype=np.float64) * phi.pts_per_angstrom
    vdw_affine = -np.asarray(vdw.origin, dtype=np.float64) * vdw.pts_per_angstrom
    n_points = np.asarray(vdw.n_points, dtype=np.int64)
    vdw_xn_max = (n_points - 2).astype(np.float64) + 0.999999
    # _vdw_at derives the cell index as int(min(xn, vdw_xn_max)), so vdw_xn_max must
    # truncate to the last valid cell. It does for any plausible grid in float64
    # (ulp near 1e2 is ~1e-14, far below the 1e-6 gap to n_points-1), but a grid
    # large enough for 0.999999 to round up to 1.0 would index one cell past the
    # end and read silently out of bounds — assert rather than trust.
    if not np.all(vdw_xn_max.astype(np.int64) == n_points - 2):
        raise ValueError(
            f"vdw grid too large for the 0.999999 fraction cap to be "
            f"representable: n_points={n_points.tolist()}, vdw_xn_max={vdw_xn_max.tolist()}")

    return ScoreTables(
        coord_xyz=np.ascontiguousarray(lig.coord_xyz, dtype=np.float64),
        conf_coord=np.ascontiguousarray(lig.conf_coord, dtype=np.int64),
        pos_charge=np.ascontiguousarray(lig.charge, dtype=np.float64)[coord_atom],
        # The unary minus is folded into the table: the kernel computed
        # `-polsolv[coord_atom] * vol`, which parses as `(-polsolv[coord_atom]) * vol`.
        # IEEE negation is an exact sign flip, so negating once here is bit-identical.
        pos_polar=-np.ascontiguousarray(lig.polsolv, dtype=np.float64)[coord_atom],
        pos_apolar=-np.ascontiguousarray(lig.apolsolv, dtype=np.float64)[coord_atom],
        pos_sqrt_a=np.ascontiguousarray(dockfiles.vdw_params.sqrt_a, dtype=np.float64)[vdwtype0],
        pos_sqrt_b=np.ascontiguousarray(dockfiles.vdw_params.sqrt_b, dtype=np.float64)[vdwtype0],
        # solvation_score.f's H-grid branch, with has_hydrogen folded in so the
        # flag drops out of every kernel signature. hydrogen_precomp is always a
        # valid array (zeros when the file is absent), and with pos_use_hydrogen
        # all-False it is simply never read.
        pos_use_hydrogen=((vdwtypes == 6) | (vdwtypes == 7)) & bool(dockfiles.solv.has_hydrogen),
        box_min=np.ascontiguousarray(box_min, dtype=np.float64),
        box_max=np.ascontiguousarray(box_max, dtype=np.float64),
        phi_affine=np.ascontiguousarray(phi_affine, dtype=np.float64),
        vdw_affine=np.ascontiguousarray(vdw_affine, dtype=np.float64),
        vdw_xn_max=np.ascontiguousarray(vdw_xn_max, dtype=np.float64),
    )
