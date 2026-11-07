"""Numba @njit compute kernels for docking hot loop (matching, scoring, minimizing).

All hot numerics live here as scalar-loop functions taking raw arrays/scalars.
The public entry points in ``dock.py`` / ``match.py`` unpack the dataclasses, call
these kernels, and re-pack the results.
"""
from __future__ import annotations

import math

import numpy as np
from numba import njit

_KT_TO_KCAL = 0.5924  # phiscore.f:111

# per-conf status (doall_conf.f / status.f) — mirror dock.py:29-31
_OK = 0
_OUTSIDE = 1
_BUMPED = 2

# matcher radices (match.py:29-31)
MAX_SPHERES = 100
MAX_NODES = 4

# Scoping for the scoring/minimizer path.
#   contract — fuse mul+add into FMA (fused multiply-add, the transform and every trilinear polynomial)
#   reassoc  — re-tree the 8-term trilinear sums; dependency depth 7 -> 3
#   nsz      — ignore the sign of zero
#   arcp     — allow reciprocal instead of division
_FM = {"contract", "reassoc", "nsz", "arcp"}


# --------------------------------------------------------------------------- #
# scoring leaves — one 8-coefficient trilinear evaluation per grid per atom
# --------------------------------------------------------------------------- #
@njit(cache=True, inline="always", fastmath=_FM)
def _tri_weights(f0, f1, f2):
    """Shared fraction products for one trilinear evaluation."""
    return f0 * f1, f0 * f2, f1 * f2


@njit(cache=True, inline="always", fastmath=_FM)
def _phi_at(px, py, pz, phi_coeffs, phi_affine, phiscale):
    """Electrostatic potential φ at a point (scoring.py:58-64, phiscore.f).

    ``phi_affine`` folds the grid affine to one FMA (fused multiply-add) per axis: phiscore.f computes
    ``(p - oldmid)*phiscale + goff``, and ``phi_affine[d] = goff - oldmid[d]*phiscale``
    turns that into ``p*phiscale + phi_affine[d]``. Should be algebraically identical and faster.
    """
    xn0 = px * phiscale + phi_affine[0]
    xn1 = py * phiscale + phi_affine[1]
    xn2 = pz * phiscale + phi_affine[2]
    c0 = int(xn0); f0 = xn0 - c0
    c1 = int(xn1); f1 = xn1 - c1
    c2 = int(xn2); f2 = xn2 - c2
    i0 = c0 - 1; i1 = c1 - 1; i2 = c2 - 1  # Fortran 1..nsize-1 -> 0..nsize-2
    f01, f02, f12 = _tri_weights(f0, f1, f2)
    return (phi_coeffs[i0, i1, i2, 0] * (f01 * f2)
            + phi_coeffs[i0, i1, i2, 1] * f01
            + phi_coeffs[i0, i1, i2, 2] * f02
            + phi_coeffs[i0, i1, i2, 3] * f12
            + phi_coeffs[i0, i1, i2, 4] * f0
            + phi_coeffs[i0, i1, i2, 5] * f1
            + phi_coeffs[i0, i1, i2, 6] * f2
            + phi_coeffs[i0, i1, i2, 7])


_FRAC_CAP = 0.999999   # chemscore.f's fraction cap


@njit(cache=True, inline="always", fastmath=_FM)
def _vdw_at(px, py, pz, ab_coeffs, vdw_affine, invgrid, gp0, gp1, gp2, vdw_xn_max):
    """vdW A/B interpolants at a point (scoring.py:67-84, chemscore.f).

    ``ab_coeffs`` is the interleaved (ngrd, 16) table — see :class:`~..grids.vdw.VdwGrid`
    for why A and B share a row. Columns 0..7 are A, 8..15 are B.

    ``vdw_affine`` folds the grid affine as in :func:`_phi_at`: chemscore.f's
    ``(p - offset)*invgrid`` becomes ``p*invgrid + vdw_affine[d]``, one FMA per axis.

    Clamping is done on ``xn`` itself rather than on ``(n, f)`` separately, costing
    one min+max per axis instead of four branches:

        original:  n = floor(xn); f = xn - n
                   if n < 0:        n = 0;      f = 0.0
                   elif n > gp-2:   n = gp-2;   f = 0.999999
                   if f < 0.0:      f = 0.0          # dead: floor => f in [0,1)
                   elif f > 0.999999: f = 0.999999   # xn just below an integer
        here:      xn = min(max(xn, 0.0), vdw_xn_max)    # vdw_xn_max = (gp-2) + 0.999999
                   n = int(xn); f = min(xn - n, 0.999999)

    """
    xn0 = px * invgrid + vdw_affine[0]
    xn1 = py * invgrid + vdw_affine[1]
    xn2 = pz * invgrid + vdw_affine[2]
    xn0 = min(max(xn0, 0.0), vdw_xn_max[0])
    xn1 = min(max(xn1, 0.0), vdw_xn_max[1])
    xn2 = min(max(xn2, 0.0), vdw_xn_max[2])
    c0 = int(xn0); f0 = min(xn0 - c0, _FRAC_CAP)
    c1 = int(xn1); f1 = min(xn1 - c1, _FRAC_CAP)
    c2 = int(xn2); f2 = min(xn2 - c2, _FRAC_CAP)
    idx = gp0 * gp1 * c2 + gp0 * c1 + c0
    f01, f02, f12 = _tri_weights(f0, f1, f2)
    f012 = f01 * f2
    a_term = (ab_coeffs[idx, 0] * f012 + ab_coeffs[idx, 1] * f01
           + ab_coeffs[idx, 2] * f02 + ab_coeffs[idx, 3] * f12
           + ab_coeffs[idx, 4] * f0 + ab_coeffs[idx, 5] * f1 + ab_coeffs[idx, 6] * f2
           + ab_coeffs[idx, 7])
    b_term = (ab_coeffs[idx, 8] * f012 + ab_coeffs[idx, 9] * f01
           + ab_coeffs[idx, 10] * f02 + ab_coeffs[idx, 11] * f12
           + ab_coeffs[idx, 12] * f0 + ab_coeffs[idx, 13] * f1 + ab_coeffs[idx, 14] * f2
           + ab_coeffs[idx, 15])
    return a_term, b_term


@njit(cache=True, inline="always", fastmath=_FM)
def _solv_at(px, py, pz, use_hydrogen, solv_heavy, solv_hydrogen, smax, sperang):
    """Volume-occluded fraction v ∈ [0,1] (scoring.py:87-105, solvation_score.f)."""
    sl0 = smax[0] - px * sperang
    sl1 = smax[1] - py * sperang
    sl2 = smax[2] - pz * sperang
    c0 = int(sl0); f0 = sl0 - c0
    c1 = int(sl1); f1 = sl1 - c1
    c2 = int(sl2); f2 = sl2 - c2
    f01, f02, f12 = _tri_weights(f0, f1, f2)
    f012 = f01 * f2
    if use_hydrogen:
        occluded = (solv_hydrogen[c0, c1, c2, 0] * f012
               + solv_hydrogen[c0, c1, c2, 1] * f01
               + solv_hydrogen[c0, c1, c2, 2] * f02
               + solv_hydrogen[c0, c1, c2, 3] * f12
               + solv_hydrogen[c0, c1, c2, 4] * f0
               + solv_hydrogen[c0, c1, c2, 5] * f1
               + solv_hydrogen[c0, c1, c2, 6] * f2
               + solv_hydrogen[c0, c1, c2, 7])
    else:
        occluded = (solv_heavy[c0, c1, c2, 0] * f012
               + solv_heavy[c0, c1, c2, 1] * f01
               + solv_heavy[c0, c1, c2, 2] * f02
               + solv_heavy[c0, c1, c2, 3] * f12
               + solv_heavy[c0, c1, c2, 4] * f0
               + solv_heavy[c0, c1, c2, 5] * f1
               + solv_heavy[c0, c1, c2, 6] * f2
               + solv_heavy[c0, c1, c2, 7])
    if occluded < 0.0:
        occluded = 0.0
    elif occluded > 1.0:
        occluded = 1.0
    return occluded


# --------------------------------------------------------------------------- #
# per-conformer scorer, split into two fused stages
# --------------------------------------------------------------------------- #
# Stage A is vdW check. It runs once per conformer from a loop that reuses
# the same rot/coml/comr/box inlined. 
#
# Stage B is the rest (elect + desolv). It runs only for conformers that pass stage A,
# and it reuses the same rot/coml/comr/box inlined.
# --------------------------------------------------------------------------- #
@njit(cache=True, fastmath=_FM, inline="always")
def _stage_a_conf(conf_start, conf_end, coord_xyz, coml, comr, rot, allmin, allmax,
                  pos_sqrt_a, pos_sqrt_b,
                  ab_coeffs, vdw_affine, vdw_invgrid, gp0, gp1, gp2, vdw_xn_max,
                  bmpvdw):
    """Transform + outside-grid gate + vdW. Returns (status, vdw, n_scored).

    The ``pos_*`` arrays (pos_charge / pos_polar / pos_apolar / pos_sqrt_a /
    pos_sqrt_b / pos_use_hydrogen) are :class:`~._tables.ScoreTables` fields
    indexed by *coordinate* position ``a`` — not atom index. They replace the
    coord_atom/vdwtype/sqrt_a/sqrt_b lookup chains, which were loop-invariant
    across orientations.

    On ``_OUTSIDE`` the partially accumulated vdW sum is discarded, exactly as
    the old pass-1/pass-2 split did by returning before pass 2 ran at all.
    """
    # Transform + box scalars
    # lc = ligand clique centroid (coml) components; rc = receptor centroid (comr).
    lc0 = coml[0]; lc1 = coml[1]; lc2 = coml[2]
    rc0 = comr[0]; rc1 = comr[1]; rc2 = comr[2]
    r00 = rot[0, 0]; r01 = rot[0, 1]; r02 = rot[0, 2]
    r10 = rot[1, 0]; r11 = rot[1, 1]; r12 = rot[1, 2]
    r20 = rot[2, 0]; r21 = rot[2, 1]; r22 = rot[2, 2]
    lo0 = allmin[0]; lo1 = allmin[1]; lo2 = allmin[2]
    hi0 = allmax[0]; hi1 = allmax[1]; hi2 = allmax[2]

    vdw = 0.0
    for a in range(conf_start, conf_end):
        dx = coord_xyz[a, 0] - lc0
        dy = coord_xyz[a, 1] - lc1
        dz = coord_xyz[a, 2] - lc2
        px = rc0 + r00 * dx + r01 * dy + r02 * dz
        py = rc1 + r10 * dx + r11 * dy + r12 * dz
        pz = rc2 + r20 * dx + r21 * dy + r22 * dz
        if (px < lo0 or px > hi0 or py < lo1
                or py > hi1 or pz < lo2 or pz > hi2):
            return _OUTSIDE, 0.0, 0
        a_term, b_term = _vdw_at(px, py, pz, ab_coeffs, vdw_affine, vdw_invgrid,
                                 gp0, gp1, gp2, vdw_xn_max)
        vdw += pos_sqrt_a[a] * a_term - pos_sqrt_b[a] * b_term
    if vdw > bmpvdw:
        # elec/polar/apolar of a bumped conf are never consumed; n_scored still counts it
        return _BUMPED, vdw, 1
    return _OK, vdw, 1


@njit(cache=True, fastmath=_FM)
def _stage_b_conf(conf_start, conf_end, coord_xyz, coml, comr, rot,
                  pos_charge, pos_polar, pos_apolar, pos_use_hydrogen,
                  phi_coeffs, phi_affine, phiscale,
                  solv_heavy, solv_hydrogen, solv_smax, solv_sperang):
    """Electrostatics + desolvation for a conformer stage A passed. (elec, polar_desolv, apolar_desolv).

    Only ever called for a conformer whose status is ``_OK``, so no need to check the box filter again.
    """
    lc0 = coml[0]; lc1 = coml[1]; lc2 = coml[2]
    rc0 = comr[0]; rc1 = comr[1]; rc2 = comr[2]
    r00 = rot[0, 0]; r01 = rot[0, 1]; r02 = rot[0, 2]
    r10 = rot[1, 0]; r11 = rot[1, 1]; r12 = rot[1, 2]
    r20 = rot[2, 0]; r21 = rot[2, 1]; r22 = rot[2, 2]

    elec_sum = 0.0
    polar_desolv = 0.0
    apolar_desolv = 0.0
    for a in range(conf_start, conf_end):
        dx = coord_xyz[a, 0] - lc0
        dy = coord_xyz[a, 1] - lc1
        dz = coord_xyz[a, 2] - lc2
        px = rc0 + r00 * dx + r01 * dy + r02 * dz
        py = rc1 + r10 * dx + r11 * dy + r12 * dz
        pz = rc2 + r20 * dx + r21 * dy + r22 * dz
        ph = _phi_at(px, py, pz, phi_coeffs, phi_affine, phiscale)
        elec_sum += pos_charge[a] * ph
        vol = _solv_at(px, py, pz, pos_use_hydrogen[a], solv_heavy, solv_hydrogen, solv_smax,
                       solv_sperang)
        polar_desolv += pos_polar[a] * vol       # pos_polar = -polsolv[coord_atom]  (sign folded)
        apolar_desolv += pos_apolar[a] * vol     # pos_apolar = -apolsolv[coord_atom]
    elec = _KT_TO_KCAL * elec_sum
    return elec, polar_desolv, apolar_desolv


# --------------------------------------------------------------------------- #
# SymDOCK: the ligand against its own symmetry mate (check_set_sym.f)
# --------------------------------------------------------------------------- #
@njit(cache=True, fastmath=_FM)
def _sym_vdw_set(set_conf_row, n_set_confs, conf_coord, coord_xyz, coml, comr, rot,
                 pos_sqrt_a, pos_sqrt_b,
                 sym_rot, sym_trans, sym_dist_sq, max_lig_lig_vdw, sym_scratch):
    """SymDOCK's ligand-ligand term for one (match, set). Returns (fails, sym_vdw).

    ``sym_vdw`` is the UNSCALED sum; the caller applies scale_lig_lig_vdw
    (score_sets.f:401). ``fails`` is check_set_sym.f's two rejections: any atom
    pair closer than sqrt(``sym_dist_sq``), or a sum above ``max_lig_lig_vdw``.
    On the distance rejection the partial sum is discarded and 0.0 returned, as
    the Fortran's caller does with it.

    The sum is over *every ordered pair* (i in the pose, j in its symmetry image),
    i == j included -- an atom interacting with its own image is a real term. It
    is NOT halvable by i<->j symmetry: the operator is not an involution (real
    ones have det ~ 1.002), so f(i, R.x_j + t) != f(j, R.x_i + t).

    ``sym_scratch`` is caller-owned (6, >=Ncoord) f64 scratch; nothing is
    allocated here.
    """
    px = sym_scratch[0]; py = sym_scratch[1]; pz = sym_scratch[2]
    sa = sym_scratch[3]; sb = sym_scratch[4]; d2 = sym_scratch[5]

    lc0 = coml[0]; lc1 = coml[1]; lc2 = coml[2]
    rc0 = comr[0]; rc1 = comr[1]; rc2 = comr[2]
    r00 = rot[0, 0]; r01 = rot[0, 1]; r02 = rot[0, 2]
    r10 = rot[1, 0]; r11 = rot[1, 1]; r12 = rot[1, 2]
    r20 = rot[2, 0]; r21 = rot[2, 1]; r22 = rot[2, 2]
    # applied raw: a real operator is not orthonormal (see grids/symmetry.py)
    s00 = sym_rot[0, 0]; s01 = sym_rot[0, 1]; s02 = sym_rot[0, 2]
    s10 = sym_rot[1, 0]; s11 = sym_rot[1, 1]; s12 = sym_rot[1, 2]
    s20 = sym_rot[2, 0]; s21 = sym_rot[2, 1]; s22 = sym_rot[2, 2]
    t0 = sym_trans[0]; t1 = sym_trans[1]; t2 = sym_trans[2]

    # Gather: transform the set's atoms into the receptor frame (transfm_conf.f, as
    # score_sets.f:300-304 does before the check) and flatten sqrt_a/sqrt_b alongside
    # them, so the N^2 loops below walk unit-stride instead of a conf/coord index
    # chain. Walk order is Fortran's set_conf -> conf_coord, so the sum below adds
    # its terms in the same order check_set_sym.f does.
    n = 0
    for k in range(n_set_confs):
        c = set_conf_row[k]
        for a in range(conf_coord[c, 0], conf_coord[c, 1]):
            dx = coord_xyz[a, 0] - lc0
            dy = coord_xyz[a, 1] - lc1
            dz = coord_xyz[a, 2] - lc2
            px[n] = rc0 + r00 * dx + r01 * dy + r02 * dz
            py[n] = rc1 + r10 * dx + r11 * dy + r12 * dz
            pz[n] = rc2 + r20 * dx + r21 * dy + r22 * dz
            sa[n] = pos_sqrt_a[a]          # = sra(atom_vdwtype(atom)) -- sqrt(A), geometric rule
            sb[n] = pos_sqrt_b[a]          # = srb(atom_vdwtype(atom)) -- sqrt(B)
            n += 1

    # j = image copy (outer), i = original copy (inner), as check_set_sym.f loops.
    # Each row is split into a branch-free distance pass and a branch-free energy
    # pass: a single fused loop carrying the clash `return` in its body does not
    # vectorize at all, and the verdict is the same either way (we just finish
    # scanning row j before returning, and the partial sum is discarded regardless).
    sym_vdw = 0.0
    for j in range(n):
        qx = s00 * px[j] + s01 * py[j] + s02 * pz[j] + t0
        qy = s10 * px[j] + s11 * py[j] + s12 * pz[j] + t1
        qz = s20 * px[j] + s21 * py[j] + s22 * pz[j] + t2
        aj = sa[j]; bj = sb[j]

        dmin = 1.0e30
        for i in range(n):
            dx = px[i] - qx
            dy = py[i] - qy
            dz = pz[i] - qz
            dd = dx * dx + dy * dy + dz * dz
            d2[i] = dd
            dmin = min(dmin, dd)
        if dmin < sym_dist_sq:
            return True, 0.0

        for i in range(n):
            # dist_sq**3 == r^6 and dist_sq**6 == r^12 (gfortran lowers the integer
            # powers to the same multiplications); one reciprocal serves both.
            inv6 = 1.0 / (d2[i] * d2[i] * d2[i])
            sym_vdw += (sa[i] * aj) * (inv6 * inv6) - (sb[i] * bj) * inv6

    # NB the ceiling is on the UNSCALED sum (check_set_sym.f:166); scale_lig_lig_vdw
    # is applied by the caller. No early exit is possible while summing: the -B/r^6
    # terms are negative, so a running sum can cross the ceiling and come back under.
    if sym_vdw > max_lig_lig_vdw:
        return True, sym_vdw
    return False, sym_vdw


@njit(cache=True, fastmath=_FM)
def _score_conf_kernel(conf_start, conf_end, coord_xyz, coml, comr, rot,
                       allmin, allmax,
                       pos_charge, pos_polar, pos_apolar, pos_sqrt_a, pos_sqrt_b, pos_use_hydrogen,
                       phi_coeffs, phi_affine, phiscale,
                       ab_coeffs, vdw_affine, vdw_invgrid, gp0, gp1, gp2, vdw_xn_max,
                       solv_heavy, solv_hydrogen, solv_smax, solv_sperang,
                       bmpvdw):
    """Score one conformer end to end: (status, elec, vdw, polar_desolv, apolar_desolv, n_scored).
    """
    status, vdw, n_scored = _stage_a_conf(conf_start, conf_end, coord_xyz, coml, comr, rot,
                               allmin, allmax, pos_sqrt_a, pos_sqrt_b,
                               ab_coeffs, vdw_affine, vdw_invgrid,
                               gp0, gp1, gp2, vdw_xn_max, bmpvdw)
    if status != _OK:
        return status, 0.0, vdw, 0.0, 0.0, n_scored
    elec, polar_desolv, apolar_desolv = _stage_b_conf(conf_start, conf_end, coord_xyz, coml, comr, rot,
                                pos_charge, pos_polar, pos_apolar, pos_use_hydrogen,
                                phi_coeffs, phi_affine, phiscale,
                                solv_heavy, solv_hydrogen, solv_smax, solv_sperang)
    return _OK, elec, vdw, polar_desolv, apolar_desolv, n_scored


# --------------------------------------------------------------------------- #
# Ligand-receptor matcher + orienter
# --------------------------------------------------------------------------- #
@njit(cache=True)
def _orient(x0, x1, n, rot, cg0, cg1, aa):
    """Least-squares rotation fitting x1 onto x0 (orient.f, Hermans-Ferro).

    Writes ``rot`` (3,3), ``cg0``/``cg1`` (3,) in place rather than allocating.
    This runs once per stored clique.
    ``x0``/``x1`` are (>=n, 3) scratch of which only the first ``n`` rows are valid,
    so the point count is passed explicitly instead of being read off ``x0.shape[0]``.
    ``aa`` is a caller-owned (3,3) workspace.
    """
    tol = 0.001
    an = 1.0 / float(n)

    for j in range(3):
        cg0[j] = 0.0
        cg1[j] = 0.0
    for i in range(n):
        for j in range(3):
            cg0[j] += x0[i, j]
            cg1[j] += x1[i, j]
    for j in range(3):
        cg0[j] *= an
        cg1[j] *= an

    for i in range(3):
        for j in range(3):
            aa[i, j] = 0.0
            rot[i, j] = 1.0 if i == j else 0.0
    for k in range(n):
        for i in range(3):
            for j in range(3):
                aa[i, j] += (x1[k, i] - cg1[i]) * (x0[k, j] - cg0[j])

    ict = 0
    ix = 0
    iflag = 0
    state = 51
    while True:
        if state == 50:
            ix += 1
            if ix < 4:
                state = 52
            elif iflag == 0:
                break
            else:
                state = 51
        if state == 51:
            iflag = 0
            ix = 1
            state = 52
        if state == 52:
            ict += 1
            if ict > 100:
                break
            iy = ix + 1
            if iy == 4:
                iy = 1
            iz = 6 - ix - iy
            a_iz_iy = aa[iz - 1, iy - 1]
            a_iy_iz = aa[iy - 1, iz - 1]
            sig = a_iz_iy - a_iy_iz
            gam = aa[iy - 1, iy - 1] + aa[iz - 1, iz - 1]
            sg = np.sqrt(sig * sig + gam * gam)
            if sg == 0.0:
                state = 50
                continue
            sg = 1.0 / sg
            if abs(sig) <= tol * abs(gam):
                state = 50
                continue
            for k in range(3):
                bb = gam * aa[iy - 1, k] + sig * aa[iz - 1, k]
                cc = gam * aa[iz - 1, k] - sig * aa[iy - 1, k]
                aa[iy - 1, k] = bb * sg
                aa[iz - 1, k] = cc * sg
                bb = gam * rot[iy - 1, k] + sig * rot[iz - 1, k]
                cc = gam * rot[iz - 1, k] - sig * rot[iy - 1, k]
                rot[iy - 1, k] = bb * sg
                rot[iz - 1, k] = cc * sg
            iflag = 1
            state = 50
            continue


@njit(cache=True, inline="always")
def _eig_sym3(m00, m01, m02, m11, m12, m22):
    """
    Eigenvalues of a symmetric 3x3, descending, by Cardano's formula, for Kabsch.
    See Joachim Koppa 2008: https://arxiv.org/pdf/physics/0610206
    """
    p1 = m01 * m01 + m02 * m02 + m12 * m12
    q = (m00 + m11 + m22) / 3.0
    if p1 <= 0.0:                       # already diagonal
        a = max(max(m00, m11), m22)
        c = min(min(m00, m11), m22)
        return a, m00 + m11 + m22 - a - c, c
    p2 = ((m00 - q) * (m00 - q) + (m11 - q) * (m11 - q)
          + (m22 - q) * (m22 - q) + 2.0 * p1)
    p = math.sqrt(p2 / 6.0)
    ip = 1.0 / p
    b00 = (m00 - q) * ip; b11 = (m11 - q) * ip; b22 = (m22 - q) * ip
    b01 = m01 * ip; b02 = m02 * ip; b12 = m12 * ip
    r = 0.5 * (b00 * (b11 * b22 - b12 * b12)
               - b01 * (b01 * b22 - b12 * b02)
               + b02 * (b01 * b12 - b11 * b02))
    r = min(max(r, -1.0), 1.0)          # guard acos against roundoff past +-1
    phi = math.acos(r) / 3.0
    e1 = q + 2.0 * p * math.cos(phi)
    e3 = q + 2.0 * p * math.cos(phi + 2.0 * math.pi / 3.0)
    return e1, 3.0 * q - e1 - e3, e3    # trace invariance beats a third cos


@njit(cache=True, inline="always")
def _null_vec3(m00, m01, m02, m11, m12, m22, lam):
    """Unit null vector of (M - lam*I) for symmetric M, via row cross products.

    Takes the largest of the three row-pair crosses: for a simple eigenvalue at
    least one pair is well separated, and picking the largest keeps the result
    away from the 0/0 a near-parallel pair would give.
    """
    a00 = m00 - lam; a11 = m11 - lam; a22 = m22 - lam
    best = -1.0
    bx = 1.0; by = 0.0; bz = 0.0
    for which in range(3):
        if which == 0:
            u0 = a00; u1 = m01; u2 = m02; v0 = m01; v1 = a11; v2 = m12
        elif which == 1:
            u0 = a00; u1 = m01; u2 = m02; v0 = m02; v1 = m12; v2 = a22
        else:
            u0 = m01; u1 = a11; u2 = m12; v0 = m02; v1 = m12; v2 = a22
        cx = u1 * v2 - u2 * v1
        cy = u2 * v0 - u0 * v2
        cz = u0 * v1 - u1 * v0
        nrm = cx * cx + cy * cy + cz * cz
        if nrm > best:
            best = nrm; bx = cx; by = cy; bz = cz
    if best <= 1e-300:
        return 1.0, 0.0, 0.0
    inv = 1.0 / math.sqrt(best)
    return bx * inv, by * inv, bz * inv


@njit(cache=True)
def _orient_kabsch(x0, x1, n, rot, cg0, cg1, aa):
    """Kabsch fit via a closed-form 3x3 SVD (Cardano on H^T H).

    Drop-in alternative to :func:`_orient`, selected by ``DockParams.orient_kabsch``.
    Same contract: writes ``rot`` with ``rot @ (x1[k] - cg1) ~= (x0[k] - cg0)``,
    and fills ``cg0``/``cg1``. ``aa`` is the correlation-matrix scratch.
    """
    an = 1.0 / float(n)
    for j in range(3):
        cg0[j] = 0.0
        cg1[j] = 0.0
    for i in range(n):
        for j in range(3):
            cg0[j] += x0[i, j]
            cg1[j] += x1[i, j]
    for j in range(3):
        cg0[j] *= an
        cg1[j] *= an
    # H = X1^T X0, same correlation matrix orient.f builds
    for i in range(3):
        for j in range(3):
            aa[i, j] = 0.0
    for k in range(n):
        for i in range(3):
            for j in range(3):
                aa[i, j] += (x1[k, i] - cg1[i]) * (x0[k, j] - cg0[j])

    # M = H^T H (symmetric PSD): eigenvectors -> V, eigenvalues -> s^2
    m00 = aa[0, 0] * aa[0, 0] + aa[1, 0] * aa[1, 0] + aa[2, 0] * aa[2, 0]
    m11 = aa[0, 1] * aa[0, 1] + aa[1, 1] * aa[1, 1] + aa[2, 1] * aa[2, 1]
    m22 = aa[0, 2] * aa[0, 2] + aa[1, 2] * aa[1, 2] + aa[2, 2] * aa[2, 2]
    m01 = aa[0, 0] * aa[0, 1] + aa[1, 0] * aa[1, 1] + aa[2, 0] * aa[2, 1]
    m02 = aa[0, 0] * aa[0, 2] + aa[1, 0] * aa[1, 2] + aa[2, 0] * aa[2, 2]
    m12 = aa[0, 1] * aa[0, 2] + aa[1, 1] * aa[1, 2] + aa[2, 1] * aa[2, 2]
    e1, e2, _e3 = _eig_sym3(m00, m01, m02, m11, m12, m22)
    v1x, v1y, v1z = _null_vec3(m00, m01, m02, m11, m12, m22, e1)
    v2x, v2y, v2z = _null_vec3(m00, m01, m02, m11, m12, m22, e2)
    # re-orthogonalise v2 against v1; v3 = v1 x v2 is cheaper and better
    # conditioned than a third null-space solve and forces a right-handed V
    dot = v1x * v2x + v1y * v2y + v1z * v2z
    v2x -= dot * v1x; v2y -= dot * v1y; v2z -= dot * v1z
    nn = math.sqrt(v2x * v2x + v2y * v2y + v2z * v2z)
    if nn < 1e-12:                      # v1, v2 degenerate: any orthogonal vector
        if abs(v1x) < 0.9:
            v2x = 1.0 - v1x * v1x; v2y = -v1x * v1y; v2z = -v1x * v1z
        else:
            v2x = -v1y * v1x; v2y = 1.0 - v1y * v1y; v2z = -v1y * v1z
        nn = math.sqrt(v2x * v2x + v2y * v2y + v2z * v2z)
    v2x /= nn; v2y /= nn; v2z /= nn
    v3x = v1y * v2z - v1z * v2y
    v3y = v1z * v2x - v1x * v2z
    v3z = v1x * v2y - v1y * v2x

    s1 = math.sqrt(max(e1, 0.0))
    s2 = math.sqrt(max(e2, 0.0))
    u1x = aa[0, 0] * v1x + aa[0, 1] * v1y + aa[0, 2] * v1z
    u1y = aa[1, 0] * v1x + aa[1, 1] * v1y + aa[1, 2] * v1z
    u1z = aa[2, 0] * v1x + aa[2, 1] * v1y + aa[2, 2] * v1z
    u2x = aa[0, 0] * v2x + aa[0, 1] * v2y + aa[0, 2] * v2z
    u2y = aa[1, 0] * v2x + aa[1, 1] * v2y + aa[1, 2] * v2z
    u2z = aa[2, 0] * v2x + aa[2, 1] * v2y + aa[2, 2] * v2z
    eps = 1e-12 * max(s1, 1.0)
    if s1 > eps:
        u1x /= s1; u1y /= s1; u1z /= s1
    if s2 > eps:
        u2x /= s2; u2y /= s2; u2z /= s2
    dot = u1x * u2x + u1y * u2y + u1z * u2z
    u2x -= dot * u1x; u2y -= dot * u1y; u2z -= dot * u1z
    nn = math.sqrt(u2x * u2x + u2y * u2y + u2z * u2z)
    if nn > 1e-12:
        u2x /= nn; u2y /= nn; u2z /= nn
    u3x = u1y * u2z - u1z * u2y
    u3y = u1z * u2x - u1x * u2z
    u3z = u1x * u2y - u1y * u2x

    rot[0, 0] = v1x * u1x + v2x * u2x + v3x * u3x
    rot[0, 1] = v1x * u1y + v2x * u2y + v3x * u3y
    rot[0, 2] = v1x * u1z + v2x * u2z + v3x * u3z
    rot[1, 0] = v1y * u1x + v2y * u2x + v3y * u3x
    rot[1, 1] = v1y * u1y + v2y * u2y + v3y * u3y
    rot[1, 2] = v1y * u1z + v2y * u2z + v3y * u3z
    rot[2, 0] = v1z * u1x + v2z * u2x + v3z * u3x
    rot[2, 1] = v1z * u1y + v2z * u2y + v3z * u3y
    rot[2, 2] = v1z * u1z + v2z * u2z + v3z * u3z


@njit(cache=True)
def _color_ok(lig_color, rec_color, colortable, lig, rec):
    """color_check.f: pass unless both colored and the table forbids the pair."""
    lig_col = lig_color[lig - 1]
    rec_col = rec_color[rec - 1]
    if lig_col > 0 and rec_col > 0 and colortable[lig_col, rec_col] == 0:
        return False
    return True


@njit(cache=True)
def _sphs_from_dists(seed_lig, seed_rec, disl, disr, nlig, nrec, tol,
                     cmatch, lig_color, rec_color, colortable, candidate_pairs):
    """sphsfromdists.f: adjacency list of pairs consistent with the seed dist."""
    n_pairs = 1
    candidate_pairs[1, 1] = seed_lig
    candidate_pairs[1, 2] = seed_rec
    row_lig = disl[seed_lig - 1]      # bind the seed rows once (2-D index -> 1-D)
    row_rec = disr[seed_rec - 1]
    for cur_lig in range(1, nlig + 1):
        if cur_lig == seed_lig:
            continue
        seed_dist = row_lig[cur_lig - 1]
        # color_check.f passes unconditionally when the ligand node is uncolored,
        # so hoist the lookup per cur_lig and skip _color_ok entirely when lig_col==0
        lig_col = lig_color[cur_lig - 1] if cmatch else 0
        for cur_rec in range(1, nrec + 1):
            if cur_rec == seed_rec:
                continue
            dist_diff = abs(row_rec[cur_rec - 1] - seed_dist)
            if dist_diff <= tol:
                if cmatch and lig_col > 0:
                    rec_col = rec_color[cur_rec - 1]
                    if rec_col > 0 and colortable[lig_col, rec_col] == 0:
                        continue
                n_pairs += 1
                candidate_pairs[n_pairs, 1] = cur_lig
                candidate_pairs[n_pairs, 2] = cur_rec
    return n_pairs


@njit(cache=True)
def _node_key(clique_nodes, n_nodes):
    """Canonical, order-independent key for a clique's node set.

    Each node hashes to ``lig + rec*MAX_SPHERES`` (< 2^14); the four hashes are sorted
    so the packed key is identical for any node ordering — exactly reproducing
    ``degeneracycheck.f``'s order-independent duplicate test. Nodes beyond
    ``n_nodes`` contribute 0 (mirrors the zero-padded original).
    """
    h0 = clique_nodes[1, 1] + clique_nodes[1, 2] * MAX_SPHERES
    h1 = clique_nodes[2, 1] + clique_nodes[2, 2] * MAX_SPHERES if n_nodes >= 2 else 0
    h2 = clique_nodes[3, 1] + clique_nodes[3, 2] * MAX_SPHERES if n_nodes >= 3 else 0
    h3 = clique_nodes[4, 1] + clique_nodes[4, 2] * MAX_SPHERES if n_nodes >= 4 else 0
    if h0 > h1:
        h0, h1 = h1, h0
    if h2 > h3:
        h2, h3 = h3, h2
    if h0 > h2:
        h0, h2 = h2, h0
    if h1 > h3:
        h1, h3 = h3, h1
    if h1 > h2:
        h1, h2 = h2, h1
    return h0 + (h1 << 14) + (h2 << 28) + (h3 << 42)


@njit(cache=True)
def _degeneracy_check(n_nodes, clique_nodes, hash_table, hash_mask):
    """degeneracycheck.f: O(1) order-independent dedup.

    Open-addressing int64 hash set keyed on the canonical node-set key. Returns
    True and inserts if the node set is new, False if already seen (in any
    order). Replaces the original O(hashcount) linear scan; the accept/reject
    decisions are identical (verified: same 1010 orientations, bit-identical
    scores). ``hash_table`` is a power-of-two table of -1 (empty), ``hash_mask`` its mask.
    """
    key = _node_key(clique_nodes, n_nodes)
    h = (key * np.int64(2654435761)) & hash_mask
    while True:
        v = hash_table[h]
        if v == -1:
            hash_table[h] = key
            return True
        if v == key:
            return False
        h = (h + 1) & hash_mask


@njit(cache=True)
def _set_rotation(n_store_nodes, clique_nodes, lig_xyz, rec_xyz, coml, comr, rot,
                  matched_lig_out, matched_rec_out, nmatch,
                  matched_lig_scratch, matched_rec_scratch, rotation_scratch, center0_scratch, center1_scratch, corr_scratch, use_kabsch):
    """fixpts.f + set_rotation.f: gather clique coords, fit, store transform.

    ``matched_lig_scratch``/``matched_rec_scratch`` are (maxnodes, 3) gather scratch and ``rotation_scratch``/``center0_scratch``/
    ``center1_scratch``/``corr_scratch`` the _orient workspace, all owned by _run_matching_kernel —
    every np.empty here was a per-clique heap allocation. Rows 0..n_store_nodes-1 of the
    gather scratch are fully overwritten below, so they conf_needed no zeroing.
    """
    if nmatch >= coml.shape[0]:
        return nmatch  # output buffer full — drop (safety net; cap sized in wrapper)
    for c in range(n_store_nodes):
        matched_rec_scratch[c, 0] = rec_xyz[clique_nodes[c + 1, 2] - 1, 0]
        matched_rec_scratch[c, 1] = rec_xyz[clique_nodes[c + 1, 2] - 1, 1]
        matched_rec_scratch[c, 2] = rec_xyz[clique_nodes[c + 1, 2] - 1, 2]
        matched_lig_scratch[c, 0] = lig_xyz[clique_nodes[c + 1, 1] - 1, 0]
        matched_lig_scratch[c, 1] = lig_xyz[clique_nodes[c + 1, 1] - 1, 1]
        matched_lig_scratch[c, 2] = lig_xyz[clique_nodes[c + 1, 1] - 1, 2]
    # center0_scratch <- receptor centroid (cgr), center1_scratch <- ligand centroid (cgl)
    # use_kabsch is loop-invariant (one INDOCK setting for the whole run), so the
    # branch predicts perfectly and LLVM hoists it; see DockParams.orient_kabsch.
    if use_kabsch:
        _orient_kabsch(matched_rec_scratch, matched_lig_scratch, n_store_nodes, rotation_scratch, center0_scratch, center1_scratch, corr_scratch)
    else:
        _orient(matched_rec_scratch, matched_lig_scratch, n_store_nodes, rotation_scratch, center0_scratch, center1_scratch, corr_scratch)
    coml[nmatch, 0] = center1_scratch[0]; coml[nmatch, 1] = center1_scratch[1]; coml[nmatch, 2] = center1_scratch[2]
    comr[nmatch, 0] = center0_scratch[0]; comr[nmatch, 1] = center0_scratch[1]; comr[nmatch, 2] = center0_scratch[2]
    for i in range(3):
        for j in range(3):
            rot[nmatch, i, j] = rotation_scratch[i, j]
    for c in range(n_store_nodes):
        matched_rec_out[nmatch, c, 0] = matched_rec_scratch[c, 0]
        matched_rec_out[nmatch, c, 1] = matched_rec_scratch[c, 1]
        matched_rec_out[nmatch, c, 2] = matched_rec_scratch[c, 2]
        matched_lig_out[nmatch, c, 0] = matched_lig_scratch[c, 0]
        matched_lig_out[nmatch, c, 1] = matched_lig_scratch[c, 1]
        matched_lig_out[nmatch, c, 2] = matched_lig_scratch[c, 2]
    return nmatch + 1


@njit(cache=True)
def _combine_matches(candidate_pairs, n_pairs, lig_xyz, rec_xyz, disl, disr, tol,
                     minnodes, maxnodes, coml, comr, rot, matched_lig_out, matched_rec_out,
                     nmatch, clique_nodes, dfs_cursor, hash_table, hash_mask,
                     matched_lig_scratch, matched_rec_scratch, rotation_scratch, center0_scratch, center1_scratch, corr_scratch, use_kabsch):
    """combinematches.f: walk clique combinations, emit transforms.

    Depth-first over increasing candidate indices, checking each new node
    against the already-chosen nodes 2..depth-1 and abandoning the subtree on the
    first inconsistent pair.
    
    The original fortran implementation  enumerated *every* increasing combination
    of maxnodes-1 candidates and only then ran the full otherdistcheck, so a single
    bad pair (i, j) was rediscovered in every combination containing both.
    """
    cap = coml.shape[0]
    if n_pairs < minnodes:
        return nmatch  # not enough matches to fill minnodes

    clique_nodes[1, 1] = candidate_pairs[1, 1]
    clique_nodes[1, 2] = candidate_pairs[1, 2]

    depth = 2
    dfs_cursor[2] = 1              # pre-incremented at the top of the loop -> starts at 2
    while depth >= 2:
        dfs_cursor[depth] += 1
        if dfs_cursor[depth] > n_pairs - (maxnodes - depth):
            depth -= 1         # level exhausted: no room left for a full clique
            continue
        i = dfs_cursor[depth]
        cand_lig = candidate_pairs[i, 1]
        cand_rec = candidate_pairs[i, 2]

        # incremental otherdistcheck: new node vdw the already-chosen 2..depth-1
        ok = True
        for a in range(2, depth):
            lig_d = disl[clique_nodes[a, 1] - 1, cand_lig - 1]
            rec_d = disr[clique_nodes[a, 2] - 1, cand_rec - 1]
            if abs(lig_d - rec_d) > tol:
                ok = False
                break
        if not ok:
            continue           # prunes this index and its whole subtree

        clique_nodes[depth, 1] = cand_lig
        clique_nodes[depth, 2] = cand_rec

        # nmatch < cap: once the output buffer is full no store can ever succeed,
        # so skipping the dedup insert too bounds hash_table's load factor at
        # cap <= hash_size/2. Without it a permissive seed can insert keep_going unique keys
        # than hash_table has slots (16384 for cap=6000) and _degeneracy_check's
        # open-addressing probe never finds an empty slot — an infinite loop.
        # Exact: past the cap every _set_rotation call was already a silent drop.
        if depth >= minnodes and nmatch < cap:
            if _degeneracy_check(depth, clique_nodes, hash_table, hash_mask):
                nmatch = _set_rotation(depth, clique_nodes, lig_xyz, rec_xyz,
                                       coml, comr, rot, matched_lig_out, matched_rec_out, nmatch,
                                       matched_lig_scratch, matched_rec_scratch, rotation_scratch, center0_scratch, center1_scratch, corr_scratch,
                                       use_kabsch)

        if depth < maxnodes:
            depth += 1
            dfs_cursor[depth] = dfs_cursor[depth - 1]   # +1 on the next iteration

    return nmatch


@njit(cache=True)
def _run_matching_kernel(lig_xyz, rec_xyz, disl, disr,
                         minnodes, maxnodes, cmatch,
                         dislim, disstep, dismax, matchgoal, match_method,
                         lig_color, rec_color, colortable, cap, use_kabsch, full_sweep):
    """search.f:326-389: seed loop + adaptive tolerance. Returns arrays+nmatch."""
    L = lig_xyz.shape[0]
    R = rec_xyz.shape[0]

    coml = np.empty((cap, 3))
    comr = np.empty((cap, 3))
    rot = np.empty((cap, 3, 3))
    matched_lig_out = np.empty((cap, maxnodes, 3))
    matched_rec_out = np.empty((cap, maxnodes, 3))
    # candidate_pairs holds at most 1+(L-1)*(R-1) adjacency rows; size it to L*R+2
    # rather than the 5001-row MAX_SPHERES worst case.
    # it was a per-seed .fill(0) from fortran, which is slow.
    candidate_pairs = np.zeros((L * R + 2, 3), dtype=np.int64)
    clique_nodes = np.zeros((MAX_NODES + 1, 3), dtype=np.int64)
    dfs_cursor = np.zeros(maxnodes + 1, dtype=np.int64)
    # O(1) degeneracy dedup: open-addressing int64 hash set, power-of-two size,
    # -1 = empty. Persists across seeds/sweeps like the old hash list did.
    hash_size = 1
    while hash_size < cap * 2:
        hash_size *= 2
    hash_table = np.full(hash_size, -1, dtype=np.int64)
    hash_mask = hash_size - 1
    # per-clique scratch for _set_rotation/_orient, allocated once per ligand:
    # Numba heap-allocates every np.empty/np.zeros/np.eye inside jitted code, and
    # these ran once per stored clique.
    matched_lig_scratch = np.empty((maxnodes, 3))
    matched_rec_scratch = np.empty((maxnodes, 3))
    rotation_scratch = np.empty((3, 3))
    center0_scratch = np.empty(3)
    center1_scratch = np.empty(3)
    corr_scratch = np.empty((3, 3))

    nmatch = 0
    current_tol = np.float32(dislim)
    dismax_f32 = np.float32(dismax)
    disstep_f32 = np.float32(disstep)
    goal = matchgoal

    keep_going = True
    while keep_going:
        for seed_lig in range(1, L + 1):
            for seed_rec in range(1, R + 1):
                if cmatch and not _color_ok(lig_color, rec_color,
                                            colortable, seed_lig, seed_rec):
                    continue
                n_pairs = _sphs_from_dists(
                    seed_lig, seed_rec, disl, disr, L, R, current_tol,
                    cmatch, lig_color, rec_color, colortable, candidate_pairs)
                nmatch = _combine_matches(
                    candidate_pairs, n_pairs, lig_xyz, rec_xyz, disl, disr, current_tol,
                    minnodes, maxnodes, coml, comr, rot, matched_lig_out, matched_rec_out,
                    nmatch, clique_nodes, dfs_cursor, hash_table, hash_mask,
                    matched_lig_scratch, matched_rec_scratch, rotation_scratch, center0_scratch, center1_scratch, corr_scratch, use_kabsch)
                if nmatch >= goal and not full_sweep:
                    break
            if nmatch >= goal and not full_sweep:
                break

        # `full_sweep` chooses where match_goal is tested. The DOCK this package ships
        # (and a classic dock64) leaves the seed loops the moment the goal is reached
        # (search.f90:319-327), landing a few matches past it. Builds from before that
        # exit -- the SymDOCK binary among them -- only test the goal here, after a
        # *complete* sweep over every (seed_lig, seed_rec) pair, so they overshoot by
        # however much that sweep yields: goal 1000 -> 1260, 4300, 5147 on the SymDOCK
        # reference case, and a different orientation ends up scoring best.
        if match_method == 1:
            keep_going = False
        elif match_method == 2:
            if nmatch >= goal or current_tol > dismax_f32:
                keep_going = False
            else:
                current_tol = current_tol + disstep_f32
        else:  # match_method == 3
            if current_tol > dismax_f32:
                keep_going = False
            else:
                current_tol = current_tol + disstep_f32

    return coml, comr, rot, matched_lig_out, matched_rec_out, nmatch


# --------------------------------------------------------------------------- #
# fused orientation loop (dock.py:143-207 + _save_set_score)
# --------------------------------------------------------------------------- #
@njit(cache=True, fastmath=_FM)
def _dock_orient_loop(nmatch, coml_all, comr_all, rot_all,
                      coord_xyz, conf_coord,
                      set_conf, set_conf_len,
                      pos_charge, pos_polar, pos_apolar, pos_sqrt_a, pos_sqrt_b, pos_use_hydrogen,
                      allmin, allmax,
                      phi_coeffs, phi_affine, phiscale,
                      ab_coeffs, vdw_affine, vdw_invgrid, gp0, gp1, gp2, vdw_xn_max,
                      solv_heavy, solv_hydrogen, solv_smax, solv_sperang,
                      escale, vscale, solvscale,
                      bmpvdw, bmpvdwrigid, nsav,
                      use_sym, sym_rot, sym_trans, sym_dist_sq, max_lig_lig_vdw,
                      scale_lig_lig_vdw, sym_scratch):
    """Score every orientation and keep the top-``nsav`` sets.

    Stage B (phi/solv) is deferred: a conformer's electrostatics/desolvation are
    only ever read when assembling a set all of whose conformers are ``_OK``, so
    the set table is walked *first* to mark which conformers any surviving set.

    With ``use_sym``, SymDOCK's ligand-ligand term is added to that same walk (see
    ``_sym_vdw_set``); without it every ``sym_*`` argument is ignored and the
    arithmetic is bit-identical to plain DOCK 3.8.
    """
    n_confs = conf_coord.shape[0]
    n_sets = set_conf.shape[0]

    c_elec = np.zeros(n_confs)
    c_vdw = np.zeros(n_confs)
    c_polar = np.zeros(n_confs)
    c_apolar = np.zeros(n_confs)
    c_status = np.empty(n_confs, dtype=np.int64)
    # set_ok caches the all-_OK verdict from the conf_needed-marking walk so the
    # assembly walk below does not recheck it (same total work as the old
    # single walk, just split either side of stage B).
    set_ok = np.empty(n_sets, dtype=np.bool_)
    conf_needed = np.empty(n_confs, dtype=np.bool_)
    # scaled lig-lig term per set, for the current match; written and read only
    # for sets that pass the symmetry gate, so it never needs clearing
    sym_set = np.empty(n_sets)

    # saved list (sorted ascending by total); +1 slot to absorb the insert
    sv_total = np.empty(nsav + 1)
    sv_elec = np.empty(nsav + 1)
    sv_vdw = np.empty(nsav + 1)
    sv_polar = np.empty(nsav + 1)
    sv_apolar = np.empty(nsav + 1)
    sv_sym = np.empty(nsav + 1)
    sv_set = np.empty(nsav + 1, dtype=np.int64)
    sv_match = np.empty(nsav + 1, dtype=np.int64)

    numscored = 0
    nsaved = 0
    saw_outside = 0
    saw_bumped = 0
    saw_sym_fail = 0

    for match_idx in range(nmatch):
        coml = coml_all[match_idx]
        comr = comr_all[match_idx]
        rot = rot_all[match_idx]

        # --- stage A: rigid conf 0 first (score_sets.f:113-157) ---
        status, vdw, n_scored = _stage_a_conf(
            conf_coord[0, 0], conf_coord[0, 1], coord_xyz, coml, comr, rot,
            allmin, allmax, pos_sqrt_a, pos_sqrt_b,
            ab_coeffs, vdw_affine, vdw_invgrid, gp0, gp1, gp2, vdw_xn_max, bmpvdw)
        numscored += n_scored
        c_status[0] = status
        if status == _OUTSIDE:
            saw_outside = 1
            continue
        c_vdw[0] = vdw
        if status == _BUMPED or vdw > bmpvdwrigid:
            saw_bumped = 1
            continue

        # --- stage A: all other confs (score_sets.f:162-225) ---
        for c in range(1, n_confs):
            status, vdw, n_scored = _stage_a_conf(
                conf_coord[c, 0], conf_coord[c, 1], coord_xyz, coml, comr, rot,
                allmin, allmax, pos_sqrt_a, pos_sqrt_b,
                ab_coeffs, vdw_affine, vdw_invgrid, gp0, gp1, gp2, vdw_xn_max, bmpvdw)
            numscored += n_scored
            c_status[c] = status
            c_vdw[c] = vdw

        # --- which confs does a surviving set actually conf_needed? ---
        for c in range(n_confs):
            conf_needed[c] = False
        any_set = False
        for s in range(n_sets):
            n_confs_in_set = set_conf_len[s]
            ok = True
            for j in range(n_confs_in_set):
                if c_status[set_conf[s, j]] != _OK:
                    ok = False
                    break
            if ok and use_sym:
                # score_sets.f:296-313 runs this *before* the conformer statuses.
                # Both are conjuncts of "this set can be saved", so the order cannot
                # change which sets are saved, their scores, or the order they reach
                # the top-N insertion in -- it only decides whether a set that already
                # failed stage A still gets symmetry-checked. Checking it last keeps
                # the N^2 scan off sets that can never be saved; for exact Fortran
                # saw_sym_fail parity, drop the `ok and`.
                fails, sym_vdw = _sym_vdw_set(
                    set_conf[s], n_confs_in_set, conf_coord, coord_xyz, coml, comr, rot,
                    pos_sqrt_a, pos_sqrt_b,
                    sym_rot, sym_trans, sym_dist_sq, max_lig_lig_vdw, sym_scratch)
                if fails:
                    ok = False
                    saw_sym_fail = 1
                else:
                    sym_set[s] = scale_lig_lig_vdw * sym_vdw
            set_ok[s] = ok
            if ok:
                any_set = True
                for j in range(n_confs_in_set):
                    conf_needed[set_conf[s, j]] = True
        if not any_set:
            continue

        # --- stage B: only for those surviving confs ---
        for c in range(n_confs):
            if conf_needed[c]:
                elec, polar_desolv, apolar_desolv = _stage_b_conf(
                    conf_coord[c, 0], conf_coord[c, 1], coord_xyz,
                    coml, comr, rot, pos_charge, pos_polar, pos_apolar, pos_use_hydrogen,
                    phi_coeffs, phi_affine, phiscale,
                    solv_heavy, solv_hydrogen, solv_smax, solv_sperang)
                c_elec[c] = elec; c_polar[c] = polar_desolv; c_apolar[c] = apolar_desolv

        # --- assemble sets (score_sets.f:279-392) ---
        for s in range(n_sets):
            if not set_ok[s]:
                continue
            n_confs_in_set = set_conf_len[s]
            set_vdw = 0.0; set_elec = 0.0; set_polar = 0.0; set_apolar = 0.0
            for j in range(n_confs_in_set):
                conf_id = set_conf[s, j]
                set_vdw += c_vdw[conf_id]
                set_elec += c_elec[conf_id]
                set_polar += c_polar[conf_id]
                set_apolar += c_apolar[conf_id]
            set_vdw *= vscale; set_elec *= escale
            set_polar *= solvscale; set_apolar *= solvscale
            # (use_sym is loop-invariant, so this branch costs nothing; written out
            #  rather than adding a zero so the plain path stays bit-identical)
            if use_sym:
                set_sym = sym_set[s]
                total = set_vdw + set_elec + set_polar + set_apolar + set_sym
            else:
                set_sym = 0.0
                total = set_vdw + set_elec + set_polar + set_apolar

            # --- save_set_score insertion (strict-inequality tie rule) ---
            n = nsaved
            if n == 0:
                pos = 0
            else:
                worst = sv_total[n - 1]
                if total < worst:
                    pos = n - 1
                    while pos > 0 and total < sv_total[pos - 1]:
                        pos -= 1
                elif total > worst and n < nsav:
                    pos = n
                else:
                    continue  # tie-with-worst, or worse-and-full: drop
            for k in range(n, pos, -1):
                sv_total[k] = sv_total[k - 1]
                sv_elec[k] = sv_elec[k - 1]
                sv_vdw[k] = sv_vdw[k - 1]
                sv_polar[k] = sv_polar[k - 1]
                sv_apolar[k] = sv_apolar[k - 1]
                sv_sym[k] = sv_sym[k - 1]
                sv_set[k] = sv_set[k - 1]
                sv_match[k] = sv_match[k - 1]
            sv_total[pos] = total
            sv_elec[pos] = set_elec
            sv_vdw[pos] = set_vdw
            sv_polar[pos] = set_polar
            sv_apolar[pos] = set_apolar
            sv_sym[pos] = set_sym
            sv_set[pos] = s
            sv_match[pos] = match_idx
            nsaved += 1
            if nsaved > nsav:
                nsaved = nsav

    return (numscored, nsaved, saw_outside, saw_bumped, saw_sym_fail,
            sv_total, sv_elec, sv_vdw, sv_polar, sv_apolar, sv_sym, sv_set, sv_match)


# --------------------------------------------------------------------------- #
# post-matching rigid-body minimizer (dockmin_sim.f + sim_simplex.f)
# --------------------------------------------------------------------------- #
# Nelder-Mead coefficients (setdef.f:114-117, hard-coded — not INDOCK-settable).
_NM_ALPHA = 1.0   # reflection
_NM_BETA = 0.5    # contraction
_NM_GAMMA = 2.0   # expansion
_NM_NVAR = 6      # 3 Euler angles (deg) + 3 translation (Å)

_BIG_ENERGY = 1.0e30


@njit(cache=True, inline="always", fastmath=_FM)
def _euler_zxz(phi_deg, theta_deg, psi_deg, r):
    """ZXZ Euler angles (degrees) -> 3x3 rotation matrix (euler2rot.f:26-48).

    Writes the caller-provided (3,3) ``r`` instead of allocating: this is called
    once per _sim_energy, which is the refiner's inner loop, and Numba
    heap-allocates every np.empty inside jitted code. All nine entries are
    assigned unconditionally below, so ``r`` needs no zeroing.
    """
    conv = math.pi / 180.0
    phi_rad = phi_deg * conv
    theta_rad = theta_deg * conv
    psi_rad = psi_deg * conv
    cosp = math.cos(phi_rad); sinp = math.sin(phi_rad)
    cost = math.cos(theta_rad); sint = math.sin(theta_rad)
    coss = math.cos(psi_rad); sins = math.sin(psi_rad)
    r[0, 0] = coss * cosp - cost * sinp * sins
    r[0, 1] = coss * sinp + cost * cosp * sins
    r[0, 2] = sins * sint
    r[1, 0] = -sins * cosp - cost * sinp * coss
    r[1, 1] = -sins * sinp + cost * cosp * coss
    r[1, 2] = coss * sint
    r[2, 0] = sint * sinp
    r[2, 1] = -sint * cosp
    r[2, 2] = cost


@njit(cache=True, fastmath=_FM)
def _sim_energy(delta, coml, rec_center_base, rotation_base, set_confs, n_set_confs,
                conf_coord, coord_xyz,
                pos_charge, pos_polar, pos_apolar, pos_sqrt_a, pos_sqrt_b, pos_use_hydrogen, allmin, allmax,
                rot_delta, rotation_scratch, rec_center_scratch,
                phi_coeffs, phi_affine, phiscale,
                ab_coeffs, vdw_affine, vdw_invgrid, gp0, gp1, gp2, vdw_xn_max,
                solv_heavy, solv_hydrogen, solv_smax, solv_sperang,
                escale, vscale, solvscale, bmpvdw,
                use_sym, sym_rot, sym_trans, sym_dist_sq, max_lig_lig_vdw, scale_lig_lig_vdw, sym_scratch):
    """Objective for the simplex (sim_energy.f -> euler2rot + rigid_min).

    Applies the 6-DOF ``delta`` on top of the base pose (``coml``/``rec_center_base``/
    ``rotation_base``): ``rot = euler(delta[:3]) @ rotation_base``, ``comr = rec_center_base + delta[3:6]``, then
    scores the chosen set's confs. Returns ``(total, elec, vdw, polar_desolv, apolar_desolv)`` in
    kcal/mol; ``total = _BIG_ENERGY`` (components 0) if any conf leaves the grid
    or bumps (rigid_min.f huge(0.0) wall).

    Stage A runs over the whole set before any stage B, so a trial pose the
    simplex throws into a bump or off the grid costs no phi/solv at all — the old
    single-conf-at-a-time loop had already paid full price for every conf ahead of
    the offending one. Each accumulator still sums in ``k`` order, so a surviving
    pose's components are bit-identical to the fused version.

    With ``use_sym`` (params.minimize_sym) SymDOCK's ligand-ligand term is recomputed
    from the trial pose and minimized along with the grid score, and its rejections
    become the same ``_BIG_ENERGY`` wall as a bump. It has to be recomputed every
    call: the operator is fixed in the receptor frame while ``delta`` moves the
    molecule inside it, so ``R @ (M @ x) + t != M @ (R @ x + t)`` -- the molecule and
    its image do not move together, and there is nothing to carry over. Without
    ``use_sym`` this is exactly plain DOCK 3.8 and ``sym`` is 0.0, which is what the
    symdock fork itself does (minimizer.f:95).
    """
    # rot_delta/rotation_scratch/rec_center_scratch are caller-owned scratch (allocated once per pose in
    # _minimize_pose_kernel): these three np.empty calls were the refiner's
    # dominant cost — it was allocation-bound, not math-bound. Every entry of all
    # three is assigned unconditionally below, and they are dead across calls, so
    # no zeroing and no aliasing hazard (rotation_base/rec_center_base are the caller's base pose
    # and are only read; _score_conf_kernel only reads rot/comr).
    _euler_zxz(delta[0], delta[1], delta[2], rot_delta)
    # rot = rot_delta @ rotation_base (euler2rot.f:51-56 — increment first, then base)
    for i in range(3):
        for j in range(3):
            rotation_scratch[i, j] = (rot_delta[i, 0] * rotation_base[0, j]
                           + rot_delta[i, 1] * rotation_base[1, j]
                           + rot_delta[i, 2] * rotation_base[2, j])
    rec_center_scratch[0] = rec_center_base[0] + delta[3]
    rec_center_scratch[1] = rec_center_base[1] + delta[4]
    rec_center_scratch[2] = rec_center_base[2] + delta[5]

    set_elec = 0.0; set_vdw = 0.0; set_polar = 0.0; set_apolar = 0.0
    for k in range(n_set_confs):
        c = set_confs[k]
        status, vdw, n_scored = _stage_a_conf(
            conf_coord[c, 0], conf_coord[c, 1], coord_xyz, coml, rec_center_scratch, rotation_scratch,
            allmin, allmax, pos_sqrt_a, pos_sqrt_b,
            ab_coeffs, vdw_affine, vdw_invgrid, gp0, gp1, gp2, vdw_xn_max, bmpvdw)
        if status != _OK:  # OUTSIDEGRIDS or BUMPED -> huge (rigid_min.f:174-200)
            return _BIG_ENERGY, 0.0, 0.0, 0.0, 0.0, 0.0
        set_vdw += vdw
    # between stage A and stage B, where score_sets.f puts it: a trial pose the
    # symmetry filters reject pays no phi/solv
    set_sym = 0.0
    if use_sym:
        fails, sym_vdw = _sym_vdw_set(
            set_confs, n_set_confs, conf_coord, coord_xyz,
            coml, rec_center_scratch, rotation_scratch, pos_sqrt_a, pos_sqrt_b,
            sym_rot, sym_trans, sym_dist_sq, max_lig_lig_vdw, sym_scratch)
        if fails:
            return _BIG_ENERGY, 0.0, 0.0, 0.0, 0.0, 0.0
        set_sym = scale_lig_lig_vdw * sym_vdw
    for k in range(n_set_confs):
        c = set_confs[k]
        elec, polar_desolv, apolar_desolv = _stage_b_conf(
            conf_coord[c, 0], conf_coord[c, 1], coord_xyz, coml, rec_center_scratch, rotation_scratch,
            pos_charge, pos_polar, pos_apolar, pos_use_hydrogen,
            phi_coeffs, phi_affine, phiscale,
            solv_heavy, solv_hydrogen, solv_smax, solv_sperang)
        set_elec += elec; set_polar += polar_desolv; set_apolar += apolar_desolv
    set_elec *= escale; set_vdw *= vscale; set_polar *= solvscale; set_apolar *= solvscale
    total = set_elec + set_vdw + set_polar + set_apolar + set_sym
    return total, set_elec, set_vdw, set_polar, set_apolar, set_sym


@njit(cache=True, fastmath=_FM)
def _minimize_pose_kernel(coml, rec_center_base, rotation_base, set_confs, n_set_confs,
                          conf_coord, coord_xyz,
                          pos_charge, pos_polar, pos_apolar, pos_sqrt_a, pos_sqrt_b, pos_use_hydrogen, allmin, allmax,
                          phi_coeffs, phi_affine, phiscale,
                          ab_coeffs, vdw_affine, vdw_invgrid, gp0, gp1, gp2, vdw_xn_max,
                          solv_heavy, solv_hydrogen, solv_smax, solv_sperang,
                          escale, vscale, solvscale, bmpvdw,
                          rot_step, trn_step, converge_tol, max_iter, restart_threshold,
                          seed,
                          use_sym, sym_rot, sym_trans, sym_dist_sq, max_lig_lig_vdw, scale_lig_lig_vdw, sym_scratch):
    """Nelder-Mead simplex + restart loop (dockmin_sim.f + sim_simplex.f).

    Minimizes the 6-DOF rigid-body delta about the base pose. Returns
    ``(best_delta, total, elec, vdw, polar_desolv, apolar_desolv, rot_final, comr_final, n_iter)``.
    Uses Numba's RNG seeded by ``seed``. Won't have parity with Fortran DOCK since PGI/gfortran's
    RNG is not reproducible in Python. (well maybe but it's a nightmare)
    """
    n_vars = _NM_NVAR
    n_points = n_vars + 1
    # per-_sim_energy-call scratch, allocated once per pose (see _sim_energy)
    rot_delta = np.empty((3, 3))
    rotation_scratch = np.empty((3, 3))
    rec_center_scratch = np.empty(3)
    simplex = np.zeros((n_points, n_vars))
    energies = np.empty(n_points)
    reflected = np.empty(n_vars)
    expanded = np.empty(n_vars)
    centroid = np.empty(n_vars)

    # vertex 0 = incoming pose (delta = 0); its energy seeds the restart loop
    energies[0] = _sim_energy(
        simplex[0], coml, rec_center_base, rotation_base, set_confs, n_set_confs,
        conf_coord, coord_xyz,
        pos_charge, pos_polar, pos_apolar, pos_sqrt_a, pos_sqrt_b, pos_use_hydrogen, allmin, allmax,
        rot_delta, rotation_scratch, rec_center_scratch,
        phi_coeffs, phi_affine, phiscale,
        ab_coeffs, vdw_affine, vdw_invgrid, gp0, gp1, gp2, vdw_xn_max,
        solv_heavy, solv_hydrogen, solv_smax, solv_sperang,
        escale, vscale, solvscale, bmpvdw,
        use_sym, sym_rot, sym_trans, sym_dist_sq, max_lig_lig_vdw, scale_lig_lig_vdw, sym_scratch)[0]
    i_best = 0
    n_iter = 0
    np.random.seed(seed)

    while True:  # restart loop (dockmin_sim.f:1300)
        old_energy = energies[i_best]
        for j in range(n_vars):
            simplex[0, j] = simplex[i_best, j]
        # energy[0] recomputed fresh so it matches the (possibly moved) vertex 0
        # (avoids dockmin_sim.f's stale simplx_energy(1) on restart)
        energies[0] = _sim_energy(
            simplex[0], coml, rec_center_base, rotation_base, set_confs, n_set_confs,
            conf_coord, coord_xyz,
            pos_charge, pos_polar, pos_apolar, pos_sqrt_a, pos_sqrt_b, pos_use_hydrogen, allmin, allmax,
            rot_delta, rotation_scratch, rec_center_scratch,
            phi_coeffs, phi_affine, phiscale,
            ab_coeffs, vdw_affine, vdw_invgrid, gp0, gp1, gp2, vdw_xn_max,
            solv_heavy, solv_hydrogen, solv_smax, solv_sperang,
            escale, vscale, solvscale, bmpvdw,
            use_sym, sym_rot, sym_trans, sym_dist_sq, max_lig_lig_vdw, scale_lig_lig_vdw, sym_scratch)[0]

        # build the other n_vars vertices by uniform ±step kicks (dockmin_sim.f:211-244)
        for i in range(1, n_points):
            for j in range(n_vars):
                rand_kick = 2.0 * (np.random.random() - 0.5)  # uniform [-1, 1]
                step = rot_step if j < 3 else trn_step
                simplex[i, j] = simplex[0, j] + step * rand_kick
            energies[i] = _sim_energy(
                simplex[i], coml, rec_center_base, rotation_base, set_confs, n_set_confs,
                conf_coord, coord_xyz,
                pos_charge, pos_polar, pos_apolar, pos_sqrt_a, pos_sqrt_b, pos_use_hydrogen, allmin, allmax,
                rot_delta, rotation_scratch, rec_center_scratch,
                phi_coeffs, phi_affine, phiscale,
                ab_coeffs, vdw_affine, vdw_invgrid, gp0, gp1, gp2, vdw_xn_max,
                solv_heavy, solv_hydrogen, solv_smax, solv_sperang,
                escale, vscale, solvscale, bmpvdw,
                use_sym, sym_rot, sym_trans, sym_dist_sq, max_lig_lig_vdw, scale_lig_lig_vdw, sym_scratch)[0]

        # --- Nelder-Mead inner loop (sim_simplex.f:2000) ---
        while True:
            i_low = 0
            if energies[0] > energies[1]:
                i_high = 0; i_next_high = 1
            else:
                i_high = 1; i_next_high = 0
            for i in range(n_points):
                if energies[i] < energies[i_low]:
                    i_low = i
                if energies[i] > energies[i_high]:
                    i_next_high = i_high
                    i_high = i
                elif energies[i] > energies[i_next_high]:
                    if i != i_high:
                        i_next_high = i

            if abs(energies[i_high] - energies[i_low]) < converge_tol:   # converged (absolute spread)
                break
            if n_iter == max_iter:                  # cumulative iteration cap
                break
            n_iter += 1

            for j in range(n_vars):
                s = 0.0
                for i in range(n_points):
                    if i != i_high:
                        s += simplex[i, j]
                centroid[j] = s / n_vars
                reflected[j] = (1.0 + _NM_ALPHA) * centroid[j] - _NM_ALPHA * simplex[i_high, j]
            e_reflected = _sim_energy(
                reflected, coml, rec_center_base, rotation_base, set_confs, n_set_confs,
                conf_coord, coord_xyz,
                pos_charge, pos_polar, pos_apolar, pos_sqrt_a, pos_sqrt_b, pos_use_hydrogen, allmin, allmax,
                rot_delta, rotation_scratch, rec_center_scratch,
                phi_coeffs, phi_affine, phiscale,
                ab_coeffs, vdw_affine, vdw_invgrid, gp0, gp1, gp2, vdw_xn_max,
                solv_heavy, solv_hydrogen, solv_smax, solv_sperang,
                escale, vscale, solvscale, bmpvdw,
                use_sym, sym_rot, sym_trans, sym_dist_sq, max_lig_lig_vdw, scale_lig_lig_vdw, sym_scratch)[0]

            if e_reflected <= energies[i_low]:
                # better than best -> try an expansion
                for j in range(n_vars):
                    expanded[j] = _NM_GAMMA * reflected[j] + (1.0 - _NM_GAMMA) * centroid[j]
                e_expanded = _sim_energy(
                    expanded, coml, rec_center_base, rotation_base, set_confs, n_set_confs,
                    conf_coord, coord_xyz,
                    pos_charge, pos_polar, pos_apolar, pos_sqrt_a, pos_sqrt_b, pos_use_hydrogen, allmin, allmax,
                    rot_delta, rotation_scratch, rec_center_scratch,
                    phi_coeffs, phi_affine, phiscale,
                    ab_coeffs, vdw_affine, vdw_invgrid, gp0, gp1, gp2, vdw_xn_max,
                    solv_heavy, solv_hydrogen, solv_smax, solv_sperang,
                    escale, vscale, solvscale, bmpvdw,
                    use_sym, sym_rot, sym_trans, sym_dist_sq, max_lig_lig_vdw, scale_lig_lig_vdw, sym_scratch)[0]
                if e_expanded < energies[i_low]:
                    for j in range(n_vars):
                        simplex[i_high, j] = expanded[j]
                    energies[i_high] = e_expanded
                else:
                    for j in range(n_vars):
                        simplex[i_high, j] = reflected[j]
                    energies[i_high] = e_reflected
            elif e_reflected >= energies[i_next_high]:
                # worse than 2nd-worst -> replace worst (if reflection helps) & contract
                if e_reflected < energies[i_high]:
                    for j in range(n_vars):
                        simplex[i_high, j] = reflected[j]
                    energies[i_high] = e_reflected
                for j in range(n_vars):
                    expanded[j] = _NM_BETA * simplex[i_high, j] + (1.0 - _NM_BETA) * centroid[j]
                e_expanded = _sim_energy(
                    expanded, coml, rec_center_base, rotation_base, set_confs, n_set_confs,
                    conf_coord, coord_xyz,
                    pos_charge, pos_polar, pos_apolar, pos_sqrt_a, pos_sqrt_b, pos_use_hydrogen, allmin, allmax,
                    rot_delta, rotation_scratch, rec_center_scratch,
                    phi_coeffs, phi_affine, phiscale,
                    ab_coeffs, vdw_affine, vdw_invgrid, gp0, gp1, gp2, vdw_xn_max,
                    solv_heavy, solv_hydrogen, solv_smax, solv_sperang,
                    escale, vscale, solvscale, bmpvdw,
                    use_sym, sym_rot, sym_trans, sym_dist_sq, max_lig_lig_vdw, scale_lig_lig_vdw, sym_scratch)[0]
                if e_expanded < energies[i_high]:
                    for j in range(n_vars):
                        simplex[i_high, j] = expanded[j]
                    energies[i_high] = e_expanded
                else:
                    # shrink every vertex toward the best (i_low)
                    for i in range(n_points):
                        if i != i_low:
                            for j in range(n_vars):
                                simplex[i, j] = 0.5 * (simplex[i, j] + simplex[i_low, j])
                            energies[i] = _sim_energy(
                                simplex[i], coml, rec_center_base, rotation_base, set_confs,
                                n_set_confs, conf_coord, coord_xyz,
                                pos_charge, pos_polar, pos_apolar, pos_sqrt_a, pos_sqrt_b, pos_use_hydrogen, allmin, allmax,
                                rot_delta, rotation_scratch, rec_center_scratch,
                                phi_coeffs, phi_affine, phiscale,
                                ab_coeffs, vdw_affine, vdw_invgrid, gp0, gp1,
                                gp2, vdw_xn_max, solv_heavy, solv_hydrogen, solv_smax,
                                solv_sperang, escale, vscale, solvscale, bmpvdw,
                                use_sym, sym_rot, sym_trans, sym_dist_sq, max_lig_lig_vdw, scale_lig_lig_vdw, sym_scratch)[0]
            else:
                # middling reflection -> keep it
                for j in range(n_vars):
                    simplex[i_high, j] = reflected[j]
                energies[i_high] = e_reflected
        # --- end Nelder-Mead ---

        i_best = 0
        for i in range(n_points):
            if energies[i] < energies[i_best]:
                i_best = i
        new_energy = energies[i_best]

        if (old_energy - new_energy >= restart_threshold) and (n_iter < max_iter):
            continue  # improved enough -> restart around the new best
        break

    # final best vertex + full component breakdown
    best_delta = np.empty(n_vars)
    for j in range(n_vars):
        best_delta[j] = simplex[i_best, j]
    total, elec, vdw, polar_desolv, apolar_desolv, sym = _sim_energy(
        best_delta, coml, rec_center_base, rotation_base, set_confs, n_set_confs,
        conf_coord, coord_xyz,
        pos_charge, pos_polar, pos_apolar, pos_sqrt_a, pos_sqrt_b, pos_use_hydrogen, allmin, allmax,
        rot_delta, rotation_scratch, rec_center_scratch,
        phi_coeffs, phi_affine, phiscale,
        ab_coeffs, vdw_affine, vdw_invgrid, gp0, gp1, gp2, vdw_xn_max,
        solv_heavy, solv_hydrogen, solv_smax, solv_sperang,
        escale, vscale, solvscale, bmpvdw,
        use_sym, sym_rot, sym_trans, sym_dist_sq, max_lig_lig_vdw, scale_lig_lig_vdw, sym_scratch)

    # rot_delta is dead after the last _sim_energy, so it is safe to reuse here.
    # rot_final/comr_final must stay fresh allocations though — they escape to
    # Python into the returned DockedPose (minimize.py), so scratch would alias.
    _euler_zxz(best_delta[0], best_delta[1], best_delta[2], rot_delta)
    rot_final = np.empty((3, 3))
    for i in range(3):
        for j in range(3):
            rot_final[i, j] = (rot_delta[i, 0] * rotation_base[0, j]
                               + rot_delta[i, 1] * rotation_base[1, j]
                               + rot_delta[i, 2] * rotation_base[2, j])
    comr_final = np.empty(3)
    comr_final[0] = rec_center_base[0] + best_delta[3]
    comr_final[1] = rec_center_base[1] + best_delta[4]
    comr_final[2] = rec_center_base[2] + best_delta[5]
    return (best_delta, total, elec, vdw, polar_desolv, apolar_desolv, sym,
            rot_final, comr_final, n_iter)
