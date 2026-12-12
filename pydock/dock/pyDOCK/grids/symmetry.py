"""SymDOCK's affine symmetry operator (``affine_transformation.txt``).

Reference: symdock/src/open_files.f:42-60. The file is exactly four
list-directed lines, ``<identifier> <v1> <v2> <v3>``, keyed on four literal
tags; the order does not matter and any other tag is a fatal error. The three
``rot_mat_row_N`` lines fill the matrix **row by row**, so it is applied as
``x' = rot_mat @ x + transl_vec`` (check_set_sym.f:76).

The operator is used raw. Real files are not exactly orthonormal (a tau/dimer
operator seen here has a -1.001 diagonal and det ~ 1.002); DOCK does a plain
``matmul`` with no normalization, and so must we — re-orthonormalizing a 0.1%
scale out of a ~300 A translation moves the image by ~0.3 A.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np


_ROW_TAGS = ("rot_mat_row_1", "rot_mat_row_2", "rot_mat_row_3")
_TRANSLATION_TAG = "transl_vec"


@dataclass(frozen=True)
class Symmetry:
    """The affine operator mapping a pose onto its symmetry mate."""
    rotation: np.ndarray     # (3, 3) f64, row-major as the file gives it (Fortran: rot_mat)
    translation: np.ndarray  # (3,) f64 (Fortran: transl_vec)

    def apply(self, xyz: np.ndarray) -> np.ndarray:
        """The symmetry image of ``xyz`` (n, 3): ``x' = R @ x + t``, per atom."""
        return xyz @ self.rotation.T + self.translation

    def __str__(self) -> str:
        rows = ", ".join(f"[{' '.join(f'{v:g}' for v in row)}]" for row in self.rotation)
        return f"Symmetry(rotation={rows}, translation=[{' '.join(f'{v:g}' for v in self.translation)}])"


def read_affine(path: Path) -> Symmetry:
    """Read an ``affine_transformation.txt`` into a :class:`Symmetry`."""
    values: dict[str, list[float]] = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            tokens = line.split()
            if not tokens:
                continue
            tag = tokens[0]
            if tag not in _ROW_TAGS and tag != _TRANSLATION_TAG:
                raise ValueError(
                    f"{path}: unknown identifier {tag!r}. An affine transformation file has "
                    f"exactly the four lines {' '.join(_ROW_TAGS)} {_TRANSLATION_TAG}, each "
                    f"followed by three numbers (open_files.f:46-57; DOCK stops on anything else).")
            if len(tokens) < 4:
                raise ValueError(f"{path}: {tag!r} needs three numbers, got {len(tokens) - 1}")
            values[tag] = [float(v) for v in tokens[1:4]]

    missing = [tag for tag in (*_ROW_TAGS, _TRANSLATION_TAG) if tag not in values]
    if missing:
        raise ValueError(f"{path}: missing {', '.join(missing)}")

    # DOCK reads these into `real` (f32) and does its arithmetic there; widening
    # f32 here costs nothing and keeps the operator bit-identical to the Fortran's.
    rotation = np.array([values[tag] for tag in _ROW_TAGS], dtype=np.float32)
    translation = np.array(values[_TRANSLATION_TAG], dtype=np.float32)
    return Symmetry(rotation=np.ascontiguousarray(rotation, dtype=np.float64),
                    translation=np.ascontiguousarray(translation, dtype=np.float64))
