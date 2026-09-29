"""DelPhi electrostatic potential grid reader.

File format: big-endian Fortran sequential unformatted (DelPhi legacy).
Reference: dock3/src/grid_reader.f:621-741 (read_delphi).
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .._fortran_io import read_fortran_record
from .._precomp import build_precomp_cube


@dataclass(frozen=True)
class PhiGrid:
    """DelPhi electrostatic potential grid, trilinear-precomputed."""
    precomp: np.ndarray         # (grid_size-1, grid_size-1, grid_size-1, 8)
    pts_per_angstrom: float     # grid points per Å (Fortran: phiscale)
    center: np.ndarray          # (3,) real-space grid center (Fortran: oldmid)
    index_offset: float         # (grid_size+1)/2 (Fortran: goff)
    grid_size: int              # points per axis (Fortran: nsize)
    grid_size_source: str = "phi.size"  # where grid_size came from (phi.size file / phi grid)


def _grid_size_from_phi(path_phi: Path) -> int:
    """Recover ``nsize`` from the phi file itself (no ``phi.size`` needed).

    The grid record (record 3) is prefixed by a big-endian Fortran length marker
    equal to ``4·nsize³``. Records 1-2 are fixed 20/70-byte labels, so we skip
    them and cube-root the marker. Reference: ``dock3/src/grid_reader.f:640``.
    """
    with open(path_phi, "rb") as f:
        _ = read_fortran_record(f, "S1", 20)       # top_label
        _ = read_fortran_record(f, "S1", 70)       # head(10) + title(60)
        marker = int(np.frombuffer(f.read(4), dtype=">i4")[0])
    n_floats = marker // 4
    grid_size = round(n_floats ** (1.0 / 3.0))
    if grid_size ** 3 != n_floats:
        raise ValueError(
            f"phi record marker {marker} is not 4·nsize³ for any integer nsize "
            f"(n_floats={n_floats}); phi file may be corrupt or not DelPhi format")
    return grid_size


def read_phi(path_phi: Path, path_size: Path | None = None) -> PhiGrid:
    """Read a DelPhi potential grid (``trim.electrostatics.phi`` + optional ``phi.size``).

    ``grid_size`` (``nsize``) is read from the ``phi.size`` file when present,
    else recovered from the phi grid's own record marker — so ``phi.size`` is
    optional. The source is recorded in ``PhiGrid.grid_size_source``.
    """
    if path_size is not None and Path(path_size).exists():
        grid_size = int(Path(path_size).read_text().split()[0])
        grid_size_source = "phi.size file"
    else:
        grid_size = _grid_size_from_phi(path_phi)
        grid_size_source = "derived from phi grid"
    with open(path_phi, "rb") as f:
        _ = read_fortran_record(f, "S1", 20)       # top_label
        _ = read_fortran_record(f, "S1", 70)       # head(10) + title(60)
        flat = read_fortran_record(f, ">f4", grid_size ** 3)
        _ = read_fortran_record(f, "S1", 16)       # bot_label
        tail = read_fortran_record(f, ">f4", 4)    # pts_per_angstrom + center(3)
    pts_per_angstrom = float(tail[0])
    center = np.asarray(tail[1:4], dtype=np.float64)

    # Fortran column-major: grid(i,j,k) ↔ flat[i + grid_size*j + grid_size**2*k]
    grid = np.asarray(flat, dtype=np.float64).reshape(
        (grid_size, grid_size, grid_size), order="F"
    )
    # ascontiguousarray, not astype: astype defaults to order="K", which would
    # preserve the F-ordering `grid` carries in from the reshape above and leave
    # Numba typing _phi_at's precomp as `A`-layout (strided loads). Also avoids a
    # redundant copy when build_precomp_cube already returned f64 C-contiguous.
    precomp = np.ascontiguousarray(build_precomp_cube(grid), dtype=np.float64)
    index_offset = (grid_size + 1) / 2.0
    return PhiGrid(precomp, pts_per_angstrom, center, index_offset, grid_size,
                   grid_size_source)
