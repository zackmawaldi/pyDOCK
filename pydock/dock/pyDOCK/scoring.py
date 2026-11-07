"""Vectorized NumPy scoring for a single pose / low throughput scoring.
For high-throughput scoring and docking, use :mod:`pyDOCK.dock_ligand`.

Reference:
    dock3/src/phiscore.f        — electrostatic interpolation + 0.5924 kT→kcal
    dock3/src/chemscore.f       — vdw interpolation, outside-grid clamping
    dock3/src/solvation_score.f — solv interpolation, H vs heavy branch
    dock3/src/score_min.f:171   — vdwscore = vdwasum - vdwbsum
    symdock/src/check_set_sym.f — SymDOCK's ligand vs. its own symmetry mate
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .grids import Dockfiles, Symmetry
from .grids.phi import PhiGrid
from .grids.solv import SolvGrid
from .grids.vdw import VdwGrid
from .ligand import Ligand


_KT_TO_KCAL = 0.5924  # phiscore.f:111


@dataclass(frozen=True)
class ScoreComponents:
    """The four DOCK energy components + their Total for a whole pose (kcal/mol)."""
    electrostatic: float
    van_der_waals: float
    polar_desolv: float
    apolar_desolv: float
    total: float


@dataclass(frozen=True)
class AtomScoreComponents:
    """Per-atom score decomposition (each field is shape (N,)).

    ``van_der_waals`` is the combined term; ``van_der_waals_repulsive`` (A) and
    ``van_der_waals_attractive`` (B) are its split, matching DOCK's per-atom
    ``vdwrepu``/``vdwattr`` columns (rescore_byatom.f:168-169).
    """
    electrostatic: np.ndarray
    van_der_waals: np.ndarray
    van_der_waals_repulsive: np.ndarray   # sqrt_a * a_term   (repulsion, +)
    van_der_waals_attractive: np.ndarray  # -sqrt_b * b_term  (attraction, -)
    polar_desolv: np.ndarray
    apolar_desolv: np.ndarray
    total: np.ndarray


def _trilinear(coeffs: np.ndarray, fx: np.ndarray, fy: np.ndarray, fz: np.ndarray) -> np.ndarray:
    """Evaluate the 8-coefficient trilinear polynomial at fractional cell position (fx,fy,fz)."""
    a1, a2, a3, a4, a5, a6, a7, a8 = (coeffs[:, i] for i in range(8))
    return (
        a1 * fx * fy * fz
        + a2 * fx * fy
        + a3 * fx * fz
        + a4 * fy * fz
        + a5 * fx
        + a6 * fy
        + a7 * fz
        + a8
    )


def _phi_potential(xyz: np.ndarray, phi: PhiGrid) -> np.ndarray:
    """Electrostatic potential φ interpolated at each atom (phiscore.f)."""
    grid_coord = (xyz - phi.center) * phi.pts_per_angstrom + phi.index_offset
    cell = np.floor(grid_coord).astype(np.int64)
    frac = grid_coord - cell
    cell0 = cell - 1  # Fortran 1..grid_size-1 → Python 0..grid_size-2
    coeffs = phi.precomp[cell0[:, 0], cell0[:, 1], cell0[:, 2], :]
    return _trilinear(coeffs, frac[:, 0], frac[:, 1], frac[:, 2])


def _vdw_terms(xyz: np.ndarray, vdw: VdwGrid):
    """vdW A-term (repulsion) and B-term (attraction) interpolants at each atom (chemscore.f)."""
    grid_coord = (xyz - vdw.origin) * vdw.pts_per_angstrom
    cell = np.floor(grid_coord).astype(np.int64)
    frac = grid_coord - cell
    n_points = vdw.n_points
    # chemscore.f:81-118 — clamp cell to [0, n_points-2] and frac appropriately
    for d in range(3):
        lo = cell[:, d] < 0
        hi = cell[:, d] > n_points[d] - 2
        cell[lo, d] = 0
        frac[lo, d] = 0.0
        cell[hi, d] = n_points[d] - 2
        frac[hi, d] = 0.999999
    frac = np.clip(frac, 0.0, 0.999999)
    idx = int(n_points[0]) * int(n_points[1]) * cell[:, 2] + int(n_points[0]) * cell[:, 1] + cell[:, 0]
    a_term = _trilinear(vdw.a_precomp[idx], frac[:, 0], frac[:, 1], frac[:, 2])
    b_term = _trilinear(vdw.b_precomp[idx], frac[:, 0], frac[:, 1], frac[:, 2])
    return a_term, b_term


def _occluded_frac(xyz: np.ndarray, vdwtype: np.ndarray, solv: SolvGrid) -> np.ndarray:
    """Receptor volume-occluded fraction v ∈ [0,1] per atom (solvation_score.f)."""
    # solvation_score.f:60-62 — sign-flipped transform
    grid_coord = solv.max_corner - xyz * solv.pts_per_angstrom
    cell = np.floor(grid_coord).astype(np.int64)
    frac = grid_coord - cell
    val_heavy = _trilinear(
        solv.heavy_precomp[cell[:, 0], cell[:, 1], cell[:, 2], :],
        frac[:, 0], frac[:, 1], frac[:, 2],
    )
    if solv.has_hydrogen:
        val_h = _trilinear(
            solv.hydrogen_precomp[cell[:, 0], cell[:, 1], cell[:, 2], :],
            frac[:, 0], frac[:, 1], frac[:, 2],
        )
        is_hydrogen = (vdwtype == 6) | (vdwtype == 7)  # solvation_score.f:71-72
        val = np.where(is_hydrogen, val_h, val_heavy)
    else:
        val = val_heavy
    return np.clip(val, 0.0, 1.0)


def volume_occluded(xyz: np.ndarray, lig: Ligand, dockfiles: Dockfiles) -> np.ndarray:
    """Per-atom receptor volume-occluded fraction v(rᵢ) ∈ [0, 1].

    This is the factor that scales ligand desolvation: a fully buried atom
    (v=1) is fully desolvated, a solvent-exposed atom (v=0) pays no penalty.
    Thin public wrapper over the internal interpolation used by
    :func:`score_pose` (see ``solvation_score.f`` and :func:`_occluded_frac`).
    """
    return _occluded_frac(xyz, lig.vdwtype, dockfiles.solv)


def score_atoms(
    xyz: np.ndarray,
    vdwtype: np.ndarray,
    charge: np.ndarray,
    polsolv: np.ndarray,
    apolsolv: np.ndarray,
    dockfiles: Dockfiles,
) -> tuple[float, float, float, float]:
    """Four energy components (elec, vdw, polar_desolv, apolar_desolv) for an atom block.

    Same kernel as :func:`score_pose` but parameterized on raw per-atom arrays
    so the sampling path can score one conformer (a subset of a molecule's
    atoms) at a time. Returns floats in kcal/mol; the caller sums/scales them.
    """
    phi = _phi_potential(xyz, dockfiles.phi)
    elec = _KT_TO_KCAL * float(np.sum(charge * phi))

    a_term, b_term = _vdw_terms(xyz, dockfiles.vdw)
    sqrt_a = dockfiles.vdw_params.sqrt_a[vdwtype - 1]  # Fortran 1-indexed
    sqrt_b = dockfiles.vdw_params.sqrt_b[vdwtype - 1]
    vdw = float(np.sum(sqrt_a * a_term) - np.sum(sqrt_b * b_term))

    occluded = _occluded_frac(xyz, vdwtype, dockfiles.solv)
    polar_desolv = -float(np.sum(polsolv * occluded))
    apolar_desolv = -float(np.sum(apolsolv * occluded))
    return elec, vdw, polar_desolv, apolar_desolv


def score_pose(xyz: np.ndarray, lig: Ligand, dockfiles: Dockfiles) -> ScoreComponents:
    """Total DOCK interaction energy of one pose (summed over all atoms)."""
    elec, vdw, polar_desolv, apolar_desolv = score_atoms(
        xyz, lig.vdwtype, lig.charge, lig.polsolv, lig.apolsolv, dockfiles)
    return ScoreComponents(
        electrostatic=elec,
        van_der_waals=vdw,
        polar_desolv=polar_desolv,
        apolar_desolv=apolar_desolv,
        total=elec + vdw + polar_desolv + apolar_desolv,
    )


def score_pose_by_atom(xyz: np.ndarray, lig: Ligand, dockfiles: Dockfiles) -> AtomScoreComponents:
    """Per-atom score decomposition for a pose.

    Identical kernel to :func:`score_pose`, but returns per-atom arrays instead of
    summing. Summing each returned field reproduces the corresponding
    :class:`ScoreComponents` field exactly (same vectorized operations, no reduction).
    """
    phi = _phi_potential(xyz, dockfiles.phi)
    elec = _KT_TO_KCAL * (lig.charge * phi)

    a_term, b_term = _vdw_terms(xyz, dockfiles.vdw)
    sqrt_a = dockfiles.vdw_params.sqrt_a[lig.vdwtype - 1]  # Fortran 1-indexed
    sqrt_b = dockfiles.vdw_params.sqrt_b[lig.vdwtype - 1]
    vdw_repulsive = sqrt_a * a_term    # A term (rescore_byatom.f:169 atom_vrs)
    vdw_attractive = -sqrt_b * b_term  # B term (rescore_byatom.f:168 atom_vas)
    vdw = vdw_repulsive + vdw_attractive

    occluded = _occluded_frac(xyz, lig.vdwtype, dockfiles.solv)
    polar_desolv = -(lig.polsolv * occluded)
    apolar_desolv = -(lig.apolsolv * occluded)

    return AtomScoreComponents(
        electrostatic=elec,
        van_der_waals=vdw,
        van_der_waals_repulsive=vdw_repulsive,
        van_der_waals_attractive=vdw_attractive,
        polar_desolv=polar_desolv,
        apolar_desolv=apolar_desolv,
        total=elec + vdw + polar_desolv + apolar_desolv,
    )


@dataclass(frozen=True)
class SymmetryTerm:
    """SymDOCK's ligand-ligand term for one pose, and why it was rejected."""
    energy: float            # the UNSCALED sum over every ordered pair (kcal/mol)
    min_distance_sq: float   # min over every ordered pair of |x_i - x'_j|^2 (Å^2)
    rejected: bool           # too close, or energy above max_lig_lig_vdw


def symmetry_vdw(xyz: np.ndarray, sqrt_a: np.ndarray, sqrt_b: np.ndarray,
                 symmetry: Symmetry, *, dist_threshold: float,
                 max_lig_lig_vdw: float) -> SymmetryTerm:
    """Lennard-Jones between a pose and its symmetry image (check_set_sym.f).

    ``xyz`` (N, 3) is the pose already in the receptor frame -- :attr:`DockedPose.xyz`.
    ``sqrt_a`` / ``sqrt_b`` are per-atom sqrt(A) / sqrt(B)
    (``dockfiles.vdw_params.sqrt_a[lig.vdwtype - 1]``); pairs combine geometrically,
    ``A_ij = sqrt(A_i) * sqrt(A_j)``. Every ordered pair contributes, ``i == j``
    included; the sum is not halvable, since the operator is not an involution.

    This is the readable twin of ``_kernels._sym_vdw_set`` and the oracle its tests
    check against: unlike the kernel it evaluates *every* pair even when the pose is
    rejected, so ``energy`` and ``min_distance_sq`` together say which of the two
    filters rejected it. O(N^2) memory, so it is for one pose at a time, not screening.
    """
    image = symmetry.apply(xyz)
    delta = xyz[:, None, :] - image[None, :, :]          # [i, j] = x_i - x'_j
    dist_sq = np.einsum("ijk,ijk->ij", delta, delta)
    inv6 = 1.0 / (dist_sq * dist_sq * dist_sq)           # as the kernel: one reciprocal
    lj = np.outer(sqrt_a, sqrt_a) * inv6 * inv6 - np.outer(sqrt_b, sqrt_b) * inv6
    energy = float(lj.sum())
    min_distance_sq = float(dist_sq.min())
    return SymmetryTerm(
        energy=energy,
        min_distance_sq=min_distance_sq,
        rejected=bool(min_distance_sq < dist_threshold ** 2 or energy > max_lig_lig_vdw),
    )


def symmetry_vdw_pose(xyz: np.ndarray, lig: Ligand, dockfiles: Dockfiles,
                      symmetry: Symmetry | None = None, *,
                      dist_threshold: float = 2.0,
                      max_lig_lig_vdw: float = 0.0) -> SymmetryTerm:
    """:func:`symmetry_vdw` for a whole molecule, taking its vdW types from ``lig``.

    ``symmetry`` defaults to ``dockfiles.symmetry``. The defaults for the two filters
    are the paper's (2.0 Å) and the reference INDOCK's (0.0 kcal/mol), the same
    defaults :class:`~pyDOCK.DockParams` carries.
    """
    if symmetry is None:
        symmetry = dockfiles.symmetry
    if symmetry is None:
        raise ValueError("no symmetry operator: load dock files holding an "
                         "affine_transformation.txt, or pass symmetry=")
    return symmetry_vdw(xyz,
                        dockfiles.vdw_params.sqrt_a[lig.vdwtype - 1],  # Fortran 1-indexed
                        dockfiles.vdw_params.sqrt_b[lig.vdwtype - 1],
                        symmetry,
                        dist_threshold=dist_threshold,
                        max_lig_lig_vdw=max_lig_lig_vdw)


__all__ = [
    "ScoreComponents",
    "AtomScoreComponents",
    "SymmetryTerm",
    "score_atoms",
    "score_pose",
    "score_pose_by_atom",
    "symmetry_vdw",
    "symmetry_vdw_pose",
    "volume_occluded",
]
