"""Docking driver: match a ligand into the site and score every orientation.

Ports the outer driver (search.f:run_search) + the per-conf/per-set scoring
(score_mol.f, score_sets.f, doall_conf.f) + the top-N pose save
(ligscoretype.f:save_set_score). ``dock_ligand`` is a thin wrapper: it runs the
matcher (match.py), unpacks the grid/ligand dataclasses into raw arrays, and
hands the whole orientation loop to the compiled ``_dock_orient_loop`` in
``_kernels.py`` (transform + outside-grid gate + vdW-first scoring + set assembly
+ strict-inequality top-N save, all @njit). Only the <=number_save saved poses are
rebuilt back in Python.

The per-pose Total is elect + vdW + psol + asol; internal strain is excluded
(INDOCK internal_scale 0). Strain values are carried through only for the
OUTDOCK tStrain/mStrain columns.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from time import perf_counter

import numpy as np

from ..grids import Dockfiles, MatchingSpheres, Symmetry
from ..ligand import Ligand
from ..scoring import AtomScoreComponents, score_pose_by_atom
from ._kernels import _dock_orient_loop
from ._tables import ScoreTables, build_score_tables, grid_limits  # noqa: F401
from .match import internal_distances, run_matching
from .params import DockParams


# the fields of a pose that OUTDOCK lists (DockedPose's attributes of the same names)
OUTDOCK_POSE_FIELDS = ("rank", "setnum", "matchnum", "electrostatic", "lig_lig_vdw", "van_der_waals",
                       "polar_desolv", "apolar_desolv", "total_strain", "max_strain", "total")


@dataclass(frozen=True)
class DockedPose:
    """One saved pose: rank + OUTDOCK indices, the four energy components + Total,
    the transformed coordinates, and the rigid-body transform that produced them."""
    rank: int              # 1-based rank by Total (best = 1)
    setnum: int            # 1-based set index (OUTDOCK setnum)
    matchnum: int          # 1-based orientation index (OUTDOCK matnum)
    electrostatic: float
    van_der_waals: float
    polar_desolv: float
    apolar_desolv: float
    total: float
    total_strain: float    # reported tStrain (not in Total)
    max_strain: float      # reported mStrain
    xyz: np.ndarray        # (N, 3) transformed coordinates of the whole molecule
    # rigid-body transform that produced ``xyz`` (needed to re-minimize the pose):
    # p = rec_center + rotation @ (x - lig_center). lig_center/rec_center are the
    # matched clique centroids.
    lig_center: np.ndarray  # (3,) ligand clique centroid (rotation center) (Fortran: coml)
    rec_center: np.ndarray  # (3,) receptor clique centroid (translation target) (Fortran: comr)
    rotation: np.ndarray    # (3, 3) rotation matrix (A->B)
    # matched sphere coordinates of the clique (OXR/OXS lines in DOCK's mol2):
    matched_rec_spheres: np.ndarray  # (max_nodes, 3) receptor matching spheres (Fortran: xor)
    matched_lig_spheres: np.ndarray  # (max_nodes, 3) ligand rigid-fragment spheres (Fortran: xos)
    # per-atom score breakdown, attached only when params.per_atom_scores is on
    # (INDOCK per_atom_scores); None otherwise. Written into the mol2 by the writer.
    atom_scores: "AtomScoreComponents | None" = None
    # SymDOCK's scaled ligand-ligand term, already included in ``total``. ``None``
    # when the run had no symmetry operator, which is what tells the OUTDOCK and
    # mol2 writers to use plain DOCK 3.8's layout.
    lig_lig_vdw: float | None = None


@dataclass(frozen=True)
class DockResult:
    """Docking result for one ligand: OUTDOCK counters, a status, ranked poses, timing."""
    name: str
    matched: int           # number of orientations generated (OUTDOCK matched)
    numscored: int         # conformers scored (OUTDOCK nscored; chemscore.f:164)
    status: str            # 'ok', 'no_match', 'outside_grids', 'bump', 'skip_size',
                           #   'symmetry_fail' (SymDOCK), or 'intra-ligand clash' /
                           #   'strain' when every set was rejected by the load-time
                           #   filters (dock_ligand gate)
    poses: list[DockedPose]  # ranked, best first (all saved; length <= number_save)
    dock_seconds: float = -1.0 # seconds spent in dock_ligand (matching + scoring + minimize)

    def outdock_rows(self, source: str = "", lig: Ligand | None = None) -> list[dict]:
        """This result as DOCK's OUTDOCK lists it: a dict per saved pose (a single one, without
        pose fields, if there is none), keyed as :mod:`pydock.dock.outdock` reads OUTDOCK.
        ``source`` is the db2 file the molecule came from; ``lig``, the molecule, adds its heavy
        atom count and charge."""
        molecule = {"name": self.name, "source": str(source), "status": self.status,
                    "matched": self.matched, "numscored": self.numscored, "seconds": self.dock_seconds}
        if lig is not None:
            molecule.update(hac=lig.total_heavy_atoms, charge=lig.total_charge)
        return [{**molecule, **{field: getattr(pose, field) for field in OUTDOCK_POSE_FIELDS}}
                for pose in self.poses] or [molecule]

    def write_mol2(self, path, lig, **kwargs) -> None:
        """Save these poses to ``path`` in DOCK's mol2 format (mol2write.f).

        Thin wrapper over :func:`pyDOCK.ligand.mol2.write_poses_mol2`; ``lig`` is
        the :class:`~pyDOCK.ligand.Ligand` this result was docked from. See that
        function for the ``number``/``ligand_source_file``/``cloud``/
        ``flexreccode`` keyword options.
        """
        from ..ligand.mol2 import write_poses_mol2
        write_poses_mol2(path, self, lig, **kwargs)


def dock_ligand(lig: Ligand, dockfiles: Dockfiles, params: DockParams, *,
                spheres: MatchingSpheres | None = None,
                symmetry: Symmetry | None = None) -> DockResult:
    """Match ``lig`` into the site, score every orientation, return ranked poses.

    The orientation search matches against ``spheres``; when omitted it uses
    ``dockfiles.matching_spheres`` (the set :func:`~pyDOCK.load_dockfiles` loaded
    alongside the grids). Pass ``spheres`` explicitly to dock against a different
    sphere set than the one bundled with the grids::

        dock_ligand(lig, dockfiles, params)                  # bundled spheres
        dock_ligand(lig, dockfiles, params, spheres=other)   # override

    ``symmetry`` works the same way for SymDOCK's affine operator: omitted, it uses
    ``dockfiles.symmetry`` (loaded from ``affine_transformation.txt``); passed, it
    overrides it, so a method-development script can dock one ligand under any
    operator it likes without touching the dock files::

        dock_ligand(lig, dockfiles, params, symmetry=Symmetry(rotation=R, translation=t))

    With an operator in play, every set is also scored against its symmetry image
    and rejected if it clashes with it (``params.sym_dist_thresh`` /
    ``max_lig_lig_vdw``); each pose's ``lig_lig_vdw`` is that term, already in ``total``.
    To dock the same dock files *without* it, drop it from them --
    ``dataclasses.replace(dockfiles, symmetry=None)`` -- since ``symmetry=None`` here
    means "whatever the dock files hold", and ``scale_lig_lig_vdw = 0`` would silence
    the term but leave its two rejection filters on.

    The full DOCK 3.8 search: distance-matrix matching (:func:`run_matching`)
    generates rigid-body orientations, the fused njit orientation loop scores
    every conformer set and keeps the top ``params.number_save`` by Total, then
    (if ``params.minimize``) each kept pose is rigid-body minimized and re-ranked.
    Returns a :class:`DockResult` whose ``poses`` are best-first — empty, with a
    ``status`` reason, when nothing survives the size / match / grid / bump /
    strain gates.
    """
    t0 = perf_counter()
    result = _dock_ligand(lig, dockfiles, params, spheres=spheres, symmetry=symmetry)
    return replace(result, dock_seconds=perf_counter() - t0)  # (timed whatever the status)


def _dock_ligand(lig: Ligand, dockfiles: Dockfiles, params: DockParams, *,
                 spheres: MatchingSpheres | None = None,
                 symmetry: Symmetry | None = None) -> DockResult:
    # start timing dock run
    t0 = perf_counter()
    
    if spheres is None:
        spheres = dockfiles.matching_spheres
    if spheres is None:
        raise ValueError(
            "no matching spheres to dock against: load them with "
            "load_dockfiles(...) or pass spheres=")

    if symmetry is None:
        symmetry = dockfiles.symmetry
    if symmetry is None and (params.sym_affine_file or params.sym_write_pair):
        # INDOCK asks for SymDOCK but the dock files have no operator: scoring would
        # silently fall back to plain DOCK 3.8 (and sym_write_pair to writing monomers),
        # which is the one failure worth refusing.
        asked = "sym_affine_file " + repr(params.sym_affine_file) if params.sym_affine_file \
            else "sym_write_pair yes"
        raise ValueError(
            f"INDOCK sets {asked}, but no "
            f"affine_transformation.txt was loaded from the dock files. Put it there "
            f"(pyDOCK finds dock files by DOCK's names), or pass symmetry= explicitly.")

    if lig.conf_coord is None:
        raise ValueError("ligand has no conformer hierarchy; read_db2 must parse "
                         "R/X/C/S records")

    # size filter (search.f:283-294)
    if (lig.total_heavy_atoms < params.atom_min or lig.total_heavy_atoms > params.atom_max):
        return DockResult(lig.name, 0, 0, "skip_size", [])

    lig_dists = internal_distances(lig.match_xyz)
    rec_dists = internal_distances(spheres.xyz)

    m = run_matching(lig.match_xyz, spheres.xyz, lig_dists, rec_dists, params,
                     lig_color=lig.match_color, rec_color=spheres.color)
    
    n_orientations = m["n_orientations"]
    if n_orientations == 0:
        return DockResult(lig.name, 0, 0, "no_match", [])
    
    lig_center_all, rec_center_all, rotation_all = (m["lig_center"], m["rec_center"], m["rotation"])
    matched_rec_all, matched_lig_all = m["matched_rec_spheres"], m["matched_lig_spheres"]

    # --- unpack dataclasses into raw arrays and run the fused njit loop ---
    # Built once per ligand and reused by every orientation below and by every
    # per-pose minimize() call in the minimize branch (see ._tables).
    tables = build_score_tables(lig, dockfiles)
    phi, vdw, solv = dockfiles.phi, dockfiles.vdw, dockfiles.solv
    nx, ny, nz = int(vdw.n_points[0]), int(vdw.n_points[1]), int(vdw.n_points[2])
    conf_coord = tables.conf_coord

    # --- intra-ligand strain/clash conformer (set) filter (score_sets.f:289-293) ---
    # pre-filter broken sets before docking to avoid wasteful scoring of conformers that will never be saved.
    nset = lig.set_conf.shape[0]
    gated = np.zeros(nset, dtype=bool)
    if params.check_clash and lig.set_broken is not None:
        gated |= lig.set_broken != 0
    if params.check_strain:
        gated |= ((lig.set_total_strain >= params.total_strain)
                  | (lig.set_max_strain >= params.max_strain))
    if gated.any():
        orig_set_idx = np.flatnonzero(~gated)      # filtered index -> db2 set index
        set_conf_kept = np.ascontiguousarray(lig.set_conf[orig_set_idx])
        set_conf_len_kept = np.ascontiguousarray(lig.set_conf_len[orig_set_idx])
    else:
        orig_set_idx = None                        # nothing gated: identity, no copy
        set_conf_kept, set_conf_len_kept = lig.set_conf, lig.set_conf_len

    # Dock!
    # SymDOCK scratch: the kernel's gather + distance buffers, sized by the coordinate
    # count (a safe upper bound for any set). Empty, with a zero operator, when off:
    # the kernel never reads them, but Numba still has to type them.
    use_sym = symmetry is not None
    sym_rot = symmetry.rotation if use_sym else np.zeros((3, 3))
    sym_trans = symmetry.translation if use_sym else np.zeros(3)
    sym_scratch = np.empty((6, tables.coord_xyz.shape[0] if use_sym else 0))

    (n_scored, n_saved, saw_outside, saw_bumped, saw_sym_fail,
     sv_total, sv_elec, sv_vdw, sv_polar, sv_apolar, sv_sym, sv_set, sv_match) = _dock_orient_loop(
        n_orientations, lig_center_all, rec_center_all, rotation_all,
        tables.coord_xyz, conf_coord,
        set_conf_kept, set_conf_len_kept,
        tables.pos_charge, tables.pos_polar, tables.pos_apolar,
        tables.pos_sqrt_a, tables.pos_sqrt_b, tables.pos_use_hydrogen,
        tables.box_min, tables.box_max,
        phi.precomp, tables.phi_affine, float(phi.pts_per_angstrom),
        vdw.ab_precomp, tables.vdw_affine, float(vdw.pts_per_angstrom),
        nx, ny, nz, tables.vdw_xn_max,
        solv.heavy_precomp, solv.hydrogen_precomp,
        solv.max_corner, int(solv.pts_per_angstrom),
        float(params.elec_scale), float(params.vdw_scale), float(params.desolv_scale),
        float(params.bump_max), float(params.bump_rigid), int(params.number_save),
        use_sym, sym_rot, sym_trans,
        float(params.sym_dist_thresh) ** 2, float(params.max_lig_lig_vdw),
        float(params.scale_lig_lig_vdw), sym_scratch)

    if n_saved == 0:
        if orig_set_idx is not None and orig_set_idx.size == 0:
            status = ("intra-ligand clash"
                      if params.check_clash and bool((lig.set_broken != 0).any())
                      else "strain")
        else:
            # A molecule that saved nothing and failed the symmetry gate anywhere is
            # reported as symmetry_fail. DOCK instead keeps one status per match,
            # overwritten by each set-level rejection in set order, and reports the last
            # match's (score_mol.f), so with max_lig_lig_vdw 0 it often ends on a
            # strained set and prints "No viable poses" where this prints symmetry_fail.
            # Reproducing that needs DOCK's per-set status bookkeeping, which pyDOCK's
            # set pre-filter above erases -- and pyDOCK cannot emit "No viable poses" at
            # all, with or without symmetry. This only ever labels a molecule that got no
            # pose; saw_sym_fail is always 0 without an operator.
            status = ("symmetry_fail" if saw_sym_fail else
                      "outside_grids" if saw_outside and not saw_bumped else
                      "bump" if saw_bumped else "no_match")
        return DockResult(lig.name, n_orientations, int(n_scored), status, [])

    # per-conf slices needed only to rebuild the <=number_save saved poses' coordinates
    conf_atoms = [lig.coord_atom[start:end] for start, end in conf_coord]
    conf_coords = [lig.coord_xyz[start:end] for start, end in conf_coord]

    # map the (possibly) filtered set index back to the db2 set index so
    # setnum, the strain columns, and minimize.py all index the correct set.
    saved_set_idx = sv_set if orig_set_idx is None else orig_set_idx[sv_set[:n_saved]]

    poses = [
        DockedPose(
            rank=i + 1,
            setnum=int(saved_set_idx[i]) + 1,
            matchnum=int(sv_match[i]) + 1,
            electrostatic=float(sv_elec[i]),
            van_der_waals=float(sv_vdw[i]),
            polar_desolv=float(sv_polar[i]),
            apolar_desolv=float(sv_apolar[i]),
            total=float(sv_total[i]),
            lig_lig_vdw=float(sv_sym[i]) if use_sym else None,
            total_strain=float(lig.set_total_strain[int(saved_set_idx[i])]),
            max_strain=float(lig.set_max_strain[int(saved_set_idx[i])]),
            xyz=_assemble_pose_xyz(int(saved_set_idx[i]), lig_center_all[int(sv_match[i])],
                                   rec_center_all[int(sv_match[i])],
                                   rotation_all[int(sv_match[i])],
                                   conf_atoms, conf_coords, lig),
            lig_center=lig_center_all[int(sv_match[i])].copy(),
            rec_center=rec_center_all[int(sv_match[i])].copy(),
            rotation=rotation_all[int(sv_match[i])].copy(),
            matched_rec_spheres=matched_rec_all[int(sv_match[i])].copy(),
            matched_lig_spheres=matched_lig_all[int(sv_match[i])].copy(),
        )
        for i in range(n_saved)
    ]

    # optional post-matching rigid-body minimization (search.f minimize branch).
    # minimize then re-rank by total (ligscoretype.f:save_set_score).
    if params.minimize:
        from .minimize import minimize
        refined = [p if p.total > params.min_cut
                   else minimize(p, lig, dockfiles, params, seed=params.iseed,
                                 tables=tables, symmetry=symmetry)
                   for p in poses]
        refined.sort(key=lambda p: p.total)
        poses = [replace(p, rank=i + 1) for i, p in enumerate(refined)]

    # optional per-atom score breakdown (INDOCK per_atom_scores; mol2write.f:196).
    # rescore only the small saved subset to get the per-atom scores.
    if params.per_atom_scores:
        poses = [replace(p, atom_scores=score_pose_by_atom(p.xyz, lig, dockfiles))
                 for p in poses]

    return DockResult(lig.name, n_orientations, int(n_scored), "ok", poses, dock_seconds=perf_counter() - t0)


def transform_conf(coords: np.ndarray, lig_center: np.ndarray,
                   rec_center: np.ndarray, rotation: np.ndarray) -> np.ndarray:
    """Apply a matching transform to a block of conformer coordinates (transfm_conf.f).

    ``p = rec_center + rotation @ (coord - lig_center)`` per atom: translate so the
    ligand clique centroid is at the origin, rotate, then translate onto the receptor
    clique centroid. Vectorized over ``coords`` (n, 3); ``rotation`` (3, 3),
    ``lig_center`` / ``rec_center`` (3,).
    """
    return (coords - lig_center) @ rotation.T + rec_center


def _assemble_pose_xyz(set_idx, lig_center, rec_center, rotation,
                       conf_atoms, conf_coords, lig):
    """Transformed coordinates of every atom for one (match, set)."""
    xyz = np.zeros((len(lig.atom_name), 3))
    for c in lig.set_conf[set_idx, :lig.set_conf_len[set_idx]]:
        xyz[conf_atoms[c]] = transform_conf(conf_coords[c], lig_center, rec_center, rotation)
    return xyz
