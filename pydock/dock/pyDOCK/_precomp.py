"""Trilinear-interpolation precompute builders matching dock3/src/grid_reader.f."""
from __future__ import annotations

import numpy as np


def build_precomp_cube(g: np.ndarray) -> np.ndarray:
    """Build per-cube (a1..a8) trilinear coefficients from a 3D grid.

    Mirrors dock3/src/grid_reader.f:695-717. The returned shape is
    (Nx-1, Ny-1, Nz-1, 8) so cube (i, j, k) covers grid corners
    g[i:i+2, j:j+2, k:k+2]. Last-axis order is (a1, a2, ..., a8) with
    a8 = corner value and a1 = trilinear cross-product term, so the
    evaluation formula is
        a1*x*y*z + a2*x*y + a3*x*z + a4*y*z + a5*x + a6*y + a7*z + a8
    """
    g000 = g[:-1, :-1, :-1]
    g001 = g[:-1, :-1, 1:]
    g010 = g[:-1, 1:, :-1]
    g100 = g[1:, :-1, :-1]
    g011 = g[:-1, 1:, 1:]
    g101 = g[1:, :-1, 1:]
    g110 = g[1:, 1:, :-1]
    g111 = g[1:, 1:, 1:]

    a8 = g000
    a7 = g001 - a8
    a6 = g010 - a8
    a5 = g100 - a8
    a4 = g011 - a7 - g010
    a3 = g101 - a7 - g100
    a2 = g110 - a6 - g100
    a1 = g111 - a4 - g101 + g100 - g110

    return np.ascontiguousarray(np.stack([a1, a2, a3, a4, a5, a6, a7, a8], axis=-1))


def build_precomp_flat(val: np.ndarray, grdpts: np.ndarray) -> np.ndarray:
    """Build (ngrd, 8) precomp for a flat 1D vdw grid.

    Mirrors dock3/src/grid_reader.f:824-885. Row index is
    array_index = gp[0]*gp[1]*nz + gp[0]*ny + nx (0-based; Fortran +1 dropped).
    Only cubes with nx<gp[0]-1, ny<gp[1]-1, nz<gp[2]-1 are filled; the rest
    are zero (unreachable after chemscore.f's clamping to [0, gp-2]).
    """
    gx, gy, gz = int(grdpts[0]), int(grdpts[1]), int(grdpts[2])
    # Fortran stores aval flat as: index = gx*gy*(k-1) + gx*(j-1) + i (1-based)
    # i is fastest, then j, then k. So in C-order reshape, axis ordering
    # must put k as the slowest axis: shape (gz, gy, gx).
    cube = val.reshape((gz, gy, gx))
    # Transpose so we can index as (i, j, k) → (x, y, z)
    cube = np.transpose(cube, (2, 1, 0))  # shape (gx, gy, gz)

    pc = build_precomp_cube(cube)  # (gx-1, gy-1, gz-1, 8)

    out = np.zeros((gx * gy * gz, 8), dtype=val.dtype)
    nx = np.arange(gx - 1)
    ny = np.arange(gy - 1)
    nz = np.arange(gz - 1)
    # Build the corresponding flat indices (0-based)
    NX, NY, NZ = np.meshgrid(nx, ny, nz, indexing="ij")
    idx = (gx * gy) * NZ + gx * NY + NX
    out[idx.ravel(), :] = pc.reshape(-1, 8)
    return out
