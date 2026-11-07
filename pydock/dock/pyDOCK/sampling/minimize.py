"""Rigid-body pose minimizer (dockmin_sim.f).

``minimize`` refines one already-scored :class:`DockedPose` by locally optimizing
the DOCK interaction energy over the 6 rigid-body degrees of freedom (3 Euler
angles + 3 translation) with a Nelder-Mead simplex, exactly as DOCK3.8 does
post-matching when ``minimize yes`` is set in INDOCK. It is a thin wrapper: it
unpacks the grid/ligand dataclasses into raw arrays and hands the whole
simplex+restart loop to the compiled ``_minimize_pose_kernel`` in ``_kernels.py``.
"""
from __future__ import annotations

import numpy as np

from ..grids import Dockfiles, Symmetry
from ..ligand import Ligand
from ._kernels import _minimize_pose_kernel
from ._tables import ScoreTables, build_score_tables
from .dock import DockedPose, transform_conf
from .params import DockParams


def minimize(pose: DockedPose, lig: Ligand, dockfiles: Dockfiles,
             params: DockParams | None = None, seed: int = 0, *,
             tables: ScoreTables | None = None,
             symmetry: Symmetry | None = None) -> DockedPose:
    """Rigid-body minimize ``pose`` and return a refined :class:`DockedPose`.

    Parameters
    ----------
    pose : the incoming (unminimized) pose; ``pose.setnum`` selects the conformer
        set and ``pose.lig_center``/``rec_center``/``rotation`` give the base
        transform to perturb.
    lig : the ligand the pose came from (per-atom types + conformer hierarchy).
    dockfiles : the scoring grids.
    params : minimization + scoring parameters; defaults to :class:`DockParams`
        (DOCK3.8 defaults: 5° / 0.2 Å kicks, sim_max_iter 500, etc.).
    seed : RNG seed for the simplex perturbations (distribution-level parity only;
        different seeds explore different local minima — see README §5/§7).
    tables : optional precomputed :class:`~._tables.ScoreTables` for this
        (lig, dockfiles) pair. ``dock_ligand`` builds them once and hands the same
        object to every per-pose call (up to ``number_save`` = 100 per ligand), which
        also hoists out the scoring-box computation. Keyword-only, so the
        positional signature stays compatible with standalone callers; they can
        omit it and the tables are rebuilt per call (cheap, O(Ncoord)).
    symmetry : SymDOCK's affine operator; defaults to ``dockfiles.symmetry``. It is
        only used when ``params.minimize_sym`` is on, and then the ligand-ligand term
        is minimized along with the grid score. Off (the default), the term is left
        out of the objective and the refined pose reports ``lig_lig_vdw = 0.0`` --
        what the symdock fork does (minimizer.f:95). Give this the same parameters
        the pose was docked with: vertex 0 of the simplex is the incoming pose, and
        it is only guaranteed to clear the symmetry filters under those.
    """
    if params is None:
        params = DockParams(verbose=False)  # internal fallback; don't spam the block
    if pose.total > params.min_cut:
        return pose
    if tables is None:
        tables = build_score_tables(lig, dockfiles)

    set_idx = pose.setnum - 1  # DockedPose.setnum is 1-based (OUTDOCK setnum)
    n_set_confs = int(lig.set_conf_len[set_idx])
    set_confs = np.ascontiguousarray(lig.set_conf[set_idx, :n_set_confs], dtype=np.int64)
    conf_coord = tables.conf_coord

    phi, vdw, solv = dockfiles.phi, dockfiles.vdw, dockfiles.solv
    nx, ny, nz = int(vdw.n_points[0]), int(vdw.n_points[1]), int(vdw.n_points[2])

    if symmetry is None:
        symmetry = dockfiles.symmetry
    use_sym = symmetry is not None and params.minimize_sym
    sym_rot = symmetry.rotation if use_sym else np.zeros((3, 3))
    sym_trans = symmetry.translation if use_sym else np.zeros(3)
    # allocated once per pose, not per simplex evaluation (see _sim_energy)
    sym_scratch = np.empty((6, tables.coord_xyz.shape[0] if use_sym else 0))

    (best_delta, total, elec, vdw, polar_desolv, apolar_desolv, sym,
     rotation_final, rec_center_final, n_iter) = \
        _minimize_pose_kernel(
            pose.lig_center, pose.rec_center, pose.rotation, set_confs, n_set_confs,
            conf_coord, tables.coord_xyz,
            tables.pos_charge, tables.pos_polar, tables.pos_apolar,
            tables.pos_sqrt_a, tables.pos_sqrt_b, tables.pos_use_hydrogen,
            tables.box_min, tables.box_max,
            phi.precomp, tables.phi_affine, float(phi.pts_per_angstrom),
            vdw.ab_precomp, tables.vdw_affine, float(vdw.pts_per_angstrom),
            nx, ny, nz, tables.vdw_xn_max,
            solv.heavy_precomp, solv.hydrogen_precomp,
            solv.max_corner, int(solv.pts_per_angstrom),
            float(params.elec_scale), float(params.vdw_scale), float(params.desolv_scale),
            float(params.bump_max),
            float(params.sim_rotation_step), float(params.sim_translation_step),
            float(params.sim_converge_tol), int(params.sim_max_iter),
            float(params.sim_restart_threshold), int(seed),
            use_sym, sym_rot, sym_trans,
            float(params.sym_dist_thresh) ** 2, float(params.max_lig_lig_vdw),
            float(params.scale_lig_lig_vdw), sym_scratch)

    # rebuild the refined coordinates: p = rec_center_final + rotation_final @ (x - lig_center)
    xyz = pose.xyz.copy()
    for c in set_confs:
        conf_start, conf_end = int(conf_coord[c, 0]), int(conf_coord[c, 1])
        atoms = lig.coord_atom[conf_start:conf_end]
        xyz[atoms] = transform_conf(lig.coord_xyz[conf_start:conf_end],
                                    pose.lig_center, rec_center_final, rotation_final)

    return DockedPose(
        rank=pose.rank, setnum=pose.setnum, matchnum=pose.matchnum,
        electrostatic=float(elec), van_der_waals=float(vdw),
        polar_desolv=float(polar_desolv), apolar_desolv=float(apolar_desolv),
        total=float(total),
        # 0.0, not None, when the pose came from a symmetry run with minimize_sym off:
        # the term really is absent from `total`, and l-l_vdW prints as 0.00, exactly
        # as the symdock fork reports a minimized pose (minimizer.f:95).
        lig_lig_vdw=None if pose.lig_lig_vdw is None else float(sym),
        total_strain=pose.total_strain, max_strain=pose.max_strain,
        xyz=xyz, lig_center=pose.lig_center, rec_center=rec_center_final,
        rotation=rotation_final,
        matched_rec_spheres=pose.matched_rec_spheres,
        matched_lig_spheres=pose.matched_lig_spheres)
