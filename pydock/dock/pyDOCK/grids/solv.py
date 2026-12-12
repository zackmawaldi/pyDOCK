"""Ligand desolvation grids (heavy + hydrogen variants).

Reference: dock3/src/grid_reader.f:954-1135 (readsol) and
           dock3/src/solvation_score.f for the sampling formula.

Header format:  (4(i4,2x),3(f8.3,1x))  ->  n_points_minus_1(1..3) (Fortran scadif),
                pts_per_angstrom (Fortran sperang), max_corner(1..3) (Fortran smax)
                (each i4 is followed by 2 spaces — not a contiguous 4i4)
Data:           (13F6.3) per line, fixed-width 6 chars per value.
Iteration:      do i=0,nm1_x; do j=0,nm1_y; do k=0,nm1_z step 13
Grid is sized (n_points_minus_1[d]+1) along each axis and indexed from 0.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .._precomp import build_precomp_cube


@dataclass(frozen=True)
class SolvGrid:
    """Ligand-desolvation occlusion grids (heavy + hydrogen), trilinear-precomputed."""
    heavy_precomp: np.ndarray       # (nx, ny, nz, 8)
    hydrogen_precomp: np.ndarray    # same shape; zeros if file missing
    has_hydrogen: bool
    pts_per_angstrom: int           # integer grid points/Å (Fortran: sperang)
    max_corner: np.ndarray          # (3,) real-space max (Fortran: smax)
    n_points_minus_1: np.ndarray    # (3,) int grid dim - 1 (Fortran: scadif)


def _read_one_solv(path: Path):
    """Read one desolvation grid file: parse the header, then the (13F6.3) data block."""
    with open(path, "r", encoding="utf-8") as f:
        header = f.readline()
        # (4(i4,2x), 3(f8.3,1x)) — each i4 is 4 chars then 2 spaces (6 char field)
        nm1_x = int(header[0:4])
        nm1_y = int(header[6:10])
        nm1_z = int(header[12:16])
        pts_per_angstrom = int(header[18:22])
        # Floats begin at char 24; each f8.3,1x is 9 chars.
        max_x = float(header[24:32])
        max_y = float(header[33:41])
        max_z = float(header[42:50])
        n_points_minus_1 = np.array([nm1_x, nm1_y, nm1_z], dtype=np.int64)
        max_corner = np.array([max_x, max_y, max_z], dtype=np.float64)

        # Grid dims (one larger than n_points_minus_1 because indices go
        # 0..n_points_minus_1 inclusive)
        nx = nm1_x + 1
        ny = nm1_y + 1
        nz = nm1_z + 1
        grid = np.zeros((nx, ny, nz), dtype=np.float64)

        # Read 13 values per line, fixed-width 6 chars each.
        for i in range(nx):
            for j in range(ny):
                k = 0
                while k < nz:
                    line = f.readline()
                    if line == "":
                        raise EOFError(
                            f"Solv grid {path} truncated at i={i}, j={j}, k={k}"
                        )
                    chunk = min(13, nz - k)
                    for c in range(chunk):
                        grid[i, j, k + c] = float(line[c * 6:(c + 1) * 6])
                    k += chunk
    return grid, pts_per_angstrom, max_corner, n_points_minus_1


def read_solv(path_heavy: Path, path_hydrogen: Path | None) -> SolvGrid:
    """Read the heavy (+ optional hydrogen) ligand-desolvation grids into a :class:`SolvGrid`."""
    grid_heavy, pts_per_angstrom, max_corner, n_points_minus_1 = _read_one_solv(path_heavy)
    heavy_precomp = build_precomp_cube(grid_heavy)

    if path_hydrogen is not None and Path(path_hydrogen).exists():
        grid_hydrogen, pts_h, max_h, nm1_h = _read_one_solv(path_hydrogen)
        if (pts_h != pts_per_angstrom
                or not np.array_equal(max_h, max_corner)
                or not np.array_equal(nm1_h, n_points_minus_1)):
            raise ValueError(
                "Hydrogen solv grid header disagrees with heavy solv grid"
            )
        hydrogen_precomp = build_precomp_cube(grid_hydrogen)
        has_hydrogen = True
    else:
        hydrogen_precomp = np.zeros_like(heavy_precomp)
        has_hydrogen = False

    return SolvGrid(
        heavy_precomp=heavy_precomp,
        hydrogen_precomp=hydrogen_precomp,
        has_hydrogen=has_hydrogen,
        pts_per_angstrom=pts_per_angstrom,
        max_corner=max_corner,
        n_points_minus_1=n_points_minus_1,
    )
