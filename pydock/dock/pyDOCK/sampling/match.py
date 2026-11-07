"""Ligand-receptor matching from DOCK 3.8

Public surface:
    intdis.f          -> internal_distances   (float32 pairwise distances)
    orient.f          -> orient               (Hermans-Ferro iterative Jacobi)
    search.f:326-389  -> run_matching         (seed loop + adaptive tolerance)

All of these functions are not used in the hot path of the docking loop, 
as they are here for hand testing / manual docking purposes.
The hot path uses the compiled @njit ports in _kernels.py.
"""
from __future__ import annotations

import numpy as np

from ._kernels import _run_matching_kernel

MAX_SPHERES = 100   # spheres.f: caps sphere count (colortable radix)


def internal_distances(coords: np.ndarray) -> np.ndarray:
    """Symmetric pairwise Euclidean distance matrix (intdis.f), float32.

    coords: (n, 3). Returns (n, n) float32 with zero diagonal.
    """
    c = coords.astype(np.float32)
    n = c.shape[0]
    d = np.zeros((n, n), dtype=np.float32)
    for i in range(n - 1):
        for j in range(i + 1, n):
            s = np.float32(0.0)
            for k in range(3):
                diff = c[i, k] - c[j, k]
                s += diff * diff
            dist = np.float32(np.sqrt(s))
            d[i, j] = dist
            d[j, i] = dist
    return d


def orient(fixed_pts: np.ndarray, moving_pts: np.ndarray):
    """Least-squares rotation fitting moving_pts onto fixed_pts (orient.f, Hermans-Ferro).

    fixed_pts: (n, 3) stationary (receptor clique). moving_pts: (n, 3) moving
    (ligand clique). Returns (rotation (3,3), fixed_center (3,), moving_center (3,))
    where, for each point, ``rotation @ (moving_pts - moving_center) ≈ (fixed_pts -
    fixed_center)``. Readable reference for the rotation solve; the docking hot path
    uses the identical @njit ``_kernels._orient``.
    """
    tol = 0.001
    n = fixed_pts.shape[0]
    inv_n = 1.0 / float(n)

    fixed_center = np.zeros(3)
    moving_center = np.zeros(3)
    for i in range(n):
        for j in range(3):
            fixed_center[j] += fixed_pts[i, j]
            moving_center[j] += moving_pts[i, j]
    fixed_center *= inv_n
    moving_center *= inv_n

    # correlation matrix corr[i,j] = Σ_k (moving_pts[k,i]-moving_center[i]) * (fixed_pts[k,j]-fixed_center[j])
    corr = np.zeros((3, 3))
    for k in range(n):
        for i in range(3):
            for j in range(3):
                corr[i, j] += (moving_pts[k, i] - moving_center[i]) * (fixed_pts[k, j] - fixed_center[j])

    rotation = np.eye(3)

    # iterative plane-rotation scheme (orient.f:114-149), 1-based ix/iy/iz
    sweep = 0
    ix = 0
    rotated = 0
    state = 51
    while True:
        if state == 50:
            ix += 1
            if ix < 4:
                state = 52
            elif rotated == 0:
                break
            else:
                state = 51
        if state == 51:
            rotated = 0
            ix = 1
            state = 52
        if state == 52:
            sweep += 1
            if sweep > 100:
                break
            iy = ix + 1
            if iy == 4:
                iy = 1
            iz = 6 - ix - iy
            a_iz_iy = corr[iz - 1, iy - 1]
            a_iy_iz = corr[iy - 1, iz - 1]
            sig = a_iz_iy - a_iy_iz
            gam = corr[iy - 1, iy - 1] + corr[iz - 1, iz - 1]
            sg = np.sqrt(sig * sig + gam * gam)
            if sg == 0.0:
                state = 50
                continue
            sg = 1.0 / sg
            if abs(sig) <= tol * abs(gam):
                state = 50
                continue
            for k in range(3):
                bb = gam * corr[iy - 1, k] + sig * corr[iz - 1, k]
                cc = gam * corr[iz - 1, k] - sig * corr[iy - 1, k]
                corr[iy - 1, k] = bb * sg
                corr[iz - 1, k] = cc * sg
                bb = gam * rotation[iy - 1, k] + sig * rotation[iz - 1, k]
                cc = gam * rotation[iz - 1, k] - sig * rotation[iy - 1, k]
                rotation[iy - 1, k] = bb * sg
                rotation[iz - 1, k] = cc * sg
            rotated = 1
            state = 50
            continue

    return rotation, fixed_center, moving_center


def run_matching(lig_xyz, rec_xyz, lig_dists, rec_dists, params,
                 lig_color=None, rec_color=None, colortable=None,
                 orient_buffer_size=200_000):
    """Generate orientations (search.f:326-389).

    lig_xyz (L,3), rec_xyz (R,3): rigid-fragment heavy atoms and receptor
    matching spheres. lig_dists (L,L), rec_dists (R,R): their float32 distance
    matrices. Returns a dict of per-orientation arrays keyed by:
    ``lig_center``/``rec_center`` (the ligand/receptor clique centroids — the
    rotation center / translation target), ``rotation``, the matched-sphere coords
    ``matched_lig_spheres``/``matched_rec_spheres`` (n_orientations, max_nodes, 3),
    and ``n_orientations`` (DOCK's ``nmatch``).
    """
    L = lig_xyz.shape[0]
    R = rec_xyz.shape[0]

    # _combine_matches' clique DFS emits from depth 2, so a size-1 (seed-only)
    # clique is unreachable there. read_indock clamps nodes to [3, MAXCTR] like
    # ckparm.f, so this only bites a hand-built DockParams — fail loudly rather
    # than silently drop the seed-only cliques the odometer used to emit.
    if int(params.min_nodes) < 2:
        raise ValueError(
            f"min_nodes must be >= 2, got {params.min_nodes} "
            "(read_indock clamps nodes_minimum to [3, 4])")

    if lig_color is None:
        lig_color = np.zeros(L, dtype=np.int64)
    if rec_color is None:
        rec_color = np.zeros(R, dtype=np.int64)
    if colortable is None:
        colortable = np.zeros((MAX_SPHERES + 1, MAX_SPHERES + 1), dtype=np.int64)

    # Size the orientation buffer (DOCK's ``cap``). match_method 2 stops within a few
    # matches of match_goal, so a tight size avoids a ~70 MB alloc per ligand. Methods
    # 1/3 have no goal cutoff, and match_full_sweep overshoots the goal by an amount
    # only the data decides -> keep the large size. (DOCK's own cap: MAXOR = 1,000,000.)
    if params.match_method == 2 and not params.match_full_sweep:
        orient_buffer_size = int(params.match_goal) + 5000

    lig_xyz = np.ascontiguousarray(lig_xyz, dtype=np.float64)
    rec_xyz = np.ascontiguousarray(rec_xyz, dtype=np.float64)
    lig_dists = np.ascontiguousarray(lig_dists, dtype=np.float32)
    rec_dists = np.ascontiguousarray(rec_dists, dtype=np.float32)
    lig_color = np.ascontiguousarray(lig_color, dtype=np.int64)
    rec_color = np.ascontiguousarray(rec_color, dtype=np.int64)
    colortable = np.ascontiguousarray(colortable, dtype=np.int64)

    (lig_center, rec_center, rotation, matched_lig_out, matched_rec_out,
     n_orientations) = _run_matching_kernel(
        lig_xyz, rec_xyz, lig_dists, rec_dists,
        int(params.min_nodes), int(params.max_nodes), bool(params.chemical_matching),
        float(params.distance_tol), float(params.distance_step), float(params.distance_max),
        int(params.match_goal), int(params.match_method),
        lig_color, rec_color, colortable, int(orient_buffer_size),
        bool(params.orient_kabsch), bool(params.match_full_sweep))

    return {
        "lig_center": lig_center[:n_orientations],
        "rec_center": rec_center[:n_orientations],
        "rotation": rotation[:n_orientations],
        "matched_lig_spheres": matched_lig_out[:n_orientations],
        "matched_rec_spheres": matched_rec_out[:n_orientations],
        "n_orientations": n_orientations,
    }
