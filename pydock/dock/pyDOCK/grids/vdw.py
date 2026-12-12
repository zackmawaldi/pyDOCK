"""VDW chemgrid (vdw.vdw), bump-map header (vdw.bmp), and AMBER vdw parameters.

References:
  - dock3/src/grid_reader.f:745-944  (read_vdw)
  - dock3/src/readvw.f:1-40          (vdw.parms.amb.mindock)
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .._fortran_io import read_fortran_record
from .._precomp import build_precomp_flat


@dataclass(frozen=True)
class VdwGrid:
    """van der Waals A/B chemgrid, trilinear-precomputed."""
    # A and B interleaved: (n_cells, 16) = a1..a8 then b1..b8 for one cell.
    #
    # chemscore.f reads A and B at the same cell index for each atom call.
    # The original Fortran code held A and B as separate (n_cells, 8) arrays.
    # In theory this is slower as two array lookups that can be made into one.
    # Hence interleaving A and B into one (n_cells, 16) array.
    #
    ab_precomp: np.ndarray        # (n_cells, 16) f64 C-contiguous
    spacing: float                # Å per grid point (Fortran: grddiv)
    pts_per_angstrom: float       # 1 / spacing (Fortran: invgrid)
    origin: np.ndarray            # (3,) real-space min corner (Fortran: offset)
    n_points: np.ndarray          # (3,) int grid points per axis (Fortran: grdpts)

    # Methods for accessing unflattened A and B precomp, as they are used for
    # debugging and manual scoring (scoring.py).
    @property
    def a_precomp(self) -> np.ndarray:
        """A (repulsion) trilinear coefficients — a strided view of columns 0..7."""
        return self.ab_precomp[:, :8]

    @property
    def b_precomp(self) -> np.ndarray:
        """B (attraction) trilinear coefficients — a strided view of columns 8..15."""
        return self.ab_precomp[:, 8:]


@dataclass(frozen=True)
class VdwParams:
    """Per-vdW-type sqrt(A) / sqrt(B) well-depth parameters (readvw.f)."""
    sqrt_a: np.ndarray   # (K,) sqrt(A) per vdw type, 0-indexed (vdwtype-1) (Fortran: sra)
    sqrt_b: np.ndarray   # (K,) sqrt(B) per vdw type (Fortran: srb)


def _read_bmp_header(path: Path):
    """Parse the ASCII header of vdw.bmp (header line + (4F8.3, 3I4) line)."""
    with open(path, "r", encoding="utf-8") as f:
        f.readline()  # "bump map" (A17)
        line = f.readline()
    # (4F8.3, 3I4): 8-char floats then 4-char ints
    spacing = float(line[0:8])
    origin_x = float(line[8:16])
    origin_y = float(line[16:24])
    origin_z = float(line[24:32])
    n_x = int(line[32:36])
    n_y = int(line[36:40])
    n_z = int(line[40:44])
    origin = np.array([origin_x, origin_y, origin_z], dtype=np.float64)
    n_points = np.array([n_x, n_y, n_z], dtype=np.int64)
    return spacing, origin, n_points


def read_vdw(path_bmp: Path, path_vdw: Path) -> VdwGrid:
    """Read the vdW chemgrid: bump-map header (``vdw.bmp``) + A/B values (``vdw.vdw``)."""
    spacing, origin, n_points = _read_bmp_header(path_bmp)
    n_cells = int(n_points[0] * n_points[1] * n_points[2])

    with open(path_vdw, "rb") as f:
        a_values = read_fortran_record(f, ">f4", n_cells)
        b_values = read_fortran_record(f, ">f4", n_cells)

    a_values = np.asarray(a_values, dtype=np.float64)
    b_values = np.asarray(b_values, dtype=np.float64)
    # Apply the "toobig" clamp that Fortran applies in-place (grid_reader.f:845-868);
    # we do it inside build_precomp_flat-equivalent by clamping first.
    TOO_BIG = 1.0e10  # vdwconsts.f sets toobig; this matches the spirit (precomp is later)
    np.minimum(a_values, TOO_BIG, out=a_values)
    np.minimum(b_values, TOO_BIG, out=b_values)

    ab_precomp = np.empty((n_cells, 16), dtype=np.float64)
    ab_precomp[:, :8] = build_precomp_flat(a_values, n_points)
    ab_precomp[:, 8:] = build_precomp_flat(b_values, n_points)

    return VdwGrid(
        ab_precomp=ab_precomp,
        spacing=spacing,
        pts_per_angstrom=1.0 / spacing,
        origin=origin,
        n_points=n_points,
    )


def read_vdw_params(path: Path) -> VdwParams:
    """Read the AMBER vdW parameters (``vdw.parms.amb.mindock``) into :class:`VdwParams`."""
    sqrt_a_list: list[float] = []
    sqrt_b_list: list[float] = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            if not line.strip() or line.lstrip().startswith("!"):
                continue
            # Fortran '(10x, F8.2, 5x, F8.2)'
            sqrt_a_list.append(float(line[10:18]))
            sqrt_b_list.append(float(line[23:31]))
    return VdwParams(
        sqrt_a=np.asarray(sqrt_a_list, dtype=np.float64),
        sqrt_b=np.asarray(sqrt_b_list, dtype=np.float64),
    )
