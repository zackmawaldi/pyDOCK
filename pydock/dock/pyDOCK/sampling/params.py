"""INDOCK keyword parser + docking parameters.

Reference: dock3/src/dokw.f (keyword -> options field), setdef.f (defaults),
ckparm.f (validation/clamps). Only the keywords the matching + scoring path
needs are consumed; unrecognised keywords are ignored (DOCK warns and skips).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path


@dataclass
class DockParams:
    """All INDOCK matching / scoring / minimization parameters (DOCK 3.8 defaults).

    Mutable: build one (from a file with :func:`read_indock`, or ``DockParams()``
    for the DOCK 3.8 defaults) and tweak any field in place before docking.

    Every construction prints the resolved parameter block to stdout; pass
    ``verbose=False`` to silence it (e.g. internal fallbacks).
    """
    # matching
    match_method: int = 2              # search.f: 1 fixed-tol, 2 adaptive-to-goal, 3 adaptive
    distance_tol: float = 0.05         # starting distance tolerance (Å) (Fortran: dislim)
    distance_step: float = 0.05        # tolerance growth step (Fortran: disstep)
    distance_max: float = 0.5          # max tolerance (Fortran: dismax)
    match_goal: int = 1000             # target match (orientation) count (match_method 2) (Fortran: matchgoal)
    timeout: float = 60.0              # per-ligand wall-time cap (s); ignored offline
    min_nodes: int = 4                 # clique node count bounds (clamped 3..4) (Fortran: minnodes)
    max_nodes: int = 4                 # (Fortran: maxnodes)
    chemical_matching: bool = False    # chemical (color) matching (Fortran: cmatch)

    '''
    orient_kabsch:
    Ligand -> Receptor orientation solver for each matched clique. Default False = orient.f's
    i.e. Method to determine the optimal transformation matrix of the ligand spheres to the receptor spheres.
    
    orient_kabsch=False -> Default Hermans-Ferro, which is what dock64 fortran binary uses.
    orient_kabsch=True  -> Kabsch fit via a closed-form 3x3 SVD (Cardano)
    
    Kabsch is the faster and analytically-closed form solution, as Hermans-Ferro is an interative fit in 3D space.
    But for historaical reasons, the default is False to maintain parity with dock64 fortran binary.
    FYI: There might be some not (extensively) tested numerical stability issues using Cardano's method for kabsch. But it seems fine.
    '''    
    orient_kabsch: bool = False

    '''
    minimize_sym:
    Whether the rigid-body minimizer's objective includes SymDOCK's ligand-ligand term.

    minimize_sym=False -> what the symdock fork does: minimizer.f:95 hard-sets the term to
                          zero, so a minimized pose is refined against the protein grids
                          alone and reports l-l_vdW = 0.00 and a Total without it. Default,
                          for parity with the dock64_affine binary.
    minimize_sym=True  -> the term is recomputed from the trial pose at every simplex
                          evaluation and minimized along with the grid score. Scientifically
                          the more sensible thing to do, and the point of SymDOCK, but it
                          costs ~6-7x per evaluation (an N^2 atom-pair loop against ~N grid
                          lookups) and cannot be compared against the Fortran.

    With minimize_sym=False a pose's pre- and post-minimization Totals are not comparable,
    since only the former carries the lig-lig term. That is faithful, not a bug.
    '''

    '''
    sym_write_pair:
    What a mol2 entry holds: the docked molecule alone, or the stacked pair.

    sym_write_pair=False -> one copy per entry, as DOCK and the symdock fork both write.
                            Default.
    sym_write_pair=True  -> each entry's TRIPOS block carries the molecule *and* the
                            symmetry mate the operator makes from it, as one MOLECULE
                            record of 2N atoms: substructure 1 'LIG1' is the docked copy,
                            substructure 2 'LIG2' the mate. The interface is what SymDOCK
                            scores, so this is what you want to look at.

    Output only -- scores, ranking and the OUTDOCK line are untouched, and the header's
    coordinates (OXS) and per-atom scores still describe the one docked copy. A reader
    that takes an entry's atom count as the ligand's will see twice as many.
    '''

    # gating / bumps
    bump_max: float = 10.0             # per-flexible-group vdw bump cutoff (INDOCK bump_maximum) (Fortran: bmpvdw)
    bump_rigid: float = 10.0           # rigid-fragment vdw bump cutoff (INDOCK bump_rigid) (Fortran: bmpvdwrigid)
    # The two cutoffs on a pose's Total below which DOCK writes it to the mol2; it applies both,
    # so the stricter one wins (search.f90:617-619). Their values here are DOCK's own defaults
    # (setdef.f90:54,78), which an INDOCK that omits the keyword gets.
    mol2_score_max: float = -10.0      # INDOCK mol2_score_maximum (Fortran: bmptotal)
    save_limit: float = 9999999.9      # INDOCK save_limit (Fortran: save_limit)

    # ligand conformer (set) filters, pre-computed in db2
    check_clash: bool = True           # enable intra-ligand clash filter
    check_strain: bool = True          # enable intra-ligand strain filter
    total_strain: float = 8.0          # total strain energy cutoff (TEU)
    max_strain: float = 3.0            # maximum strain energy cutoff (TEU)

    # ligand size filter
    atom_min: int = 0                  # (Fortran: natmin)
    atom_max: int = 1_000_000          # (Fortran: natmax)

    # score scales (score_sets.f)
    elec_scale: float = 1.0            # (Fortran: escale)
    vdw_scale: float = 1.0             # (Fortran: vscale)
    desolv_scale: float = 1.0          # (Fortran: solvscale)
    internal_scale: float = 1.0

    # output
    number_save: int = 1               # INDOCK number_save: poses kept in the top-N list (Fortran: nsav)
    number_write: int = 1              # INDOCK number_write: at most this many poses written to the mol2 (Fortran: nwrite)
    per_atom_scores: bool = False      # write a per-atom score breakdown into the mol2 (INDOCK per_atom_scores)

    # post-matching rigid-body Nelder-Mead simplex minimization (dockmin_sim.f, setdef.f defaults).
    # only number_save poses will be minimized
    minimize: bool = True              # enable minimization
    sim_max_iter: int = 500            # max simplex iterations, cumulative over restarts (Fortran: sim_itmax)
    sim_translation_step: float = 0.2  # initial random translation kick (Å) (Fortran: sim_trnstep)
    sim_rotation_step: float = 5.0     # initial random rotation kick (deg) (Fortran: sim_rotstep)
    sim_restart_threshold: float = 1.0 # min improvement (kcal) to trigger a restart (Fortran: sim_need_to_restart)
    sim_converge_tol: float = 0.1      # convergence: |E_hi - E_lo| threshold (kcal) (Fortran: sim_cnvrge)
    min_cut: float = 1.0e15            # skip minimizing poses scoring above this
    iseed: int = 777                   # RNG seed

    # SymDOCK: the ligand's interaction with its own symmetry mate (check_set_sym.f,
    # dokw.f:656-667). Only used when the dock files hold an affine_transformation.txt
    # (Dockfiles.symmetry). The symdock fork gives these no defaults at all -- setdef.f
    # has no entry, so an INDOCK that omits one gets whatever the uninitialized `real`
    # held. These are the paper's values, which the reference INDOCK also uses.
    sym_dist_thresh: float = 2.0       # reject a pose with any atom this close (Å) to the mate (Fortran: sym_thresh)
    max_lig_lig_vdw: float = 0.0       # reject a pose whose UNSCALED lig-lig vdW is above this
    scale_lig_lig_vdw: float = 1.0     # weight of the lig-lig vdW term in Total
    sym_affine_file: str = ""          # INDOCK's path to the operator; pyDOCK finds it by name
                                       #   instead (as it does every dock file), and only uses
                                       #   this to notice an INDOCK that asks for SymDOCK when
                                       #   the dock files have no affine_transformation.txt
    minimize_sym: bool = False         # pyDOCK extension; see the note below
    sym_write_pair: bool = False       # pyDOCK extension; see the note below
    
    
    # unrecognized keywords from the INDOCK file (for logging / debugging)
    unrecognized: list[str] = field(default_factory=list)

    # Print the resolved parameter block to stdout on construction. Excluded from
    # repr/eq so two param sets compare equal regardless of how they were logged.
    verbose: bool = field(default=True, repr=False, compare=False)

    def __post_init__(self) -> None:
        # Announce the resolved parameters on every construction — DockParams()
        # defaults or read_indock() from a file alike.
        if self.verbose:
            print(self)

    def __str__(self) -> str:
        lines = ["DockParams:"]

        def section(title: str, names: list[str]) -> None:
            lines.append(f"  [{title}]")
            for name in names:
                lines.append(f"    {name:22s}= {getattr(self, name)}")

        section("matching", ["match_method", "distance_tol", "distance_step",
                             "distance_max", "match_goal", "timeout",
                             "min_nodes", "max_nodes", "chemical_matching",
                             "orient_kabsch"])
        section("gating", ["bump_max", "bump_rigid", "mol2_score_max", "save_limit"])
        section("filters", ["check_clash", "check_strain",
                            "total_strain", "max_strain"])
        section("size", ["atom_min", "atom_max"])
        section("scales", ["elec_scale", "vdw_scale",
                           "desolv_scale", "internal_scale"])
        section("output", ["number_save", "number_write", "per_atom_scores"])
        section("minimize", ["minimize", "sim_max_iter", "sim_translation_step",
                             "sim_rotation_step", "sim_restart_threshold",
                             "sim_converge_tol", "min_cut", "iseed"])
        section("symmetry (SymDOCK)", ["sym_affine_file", "sym_dist_thresh",
                                       "max_lig_lig_vdw", "scale_lig_lig_vdw",
                                       "minimize_sym", "sym_write_pair"])
        section("unrecognised/unimplemented keywords in INDOCK", ["unrecognized"])
        return "\n".join(lines)


# historical INDOCK keyword -> DockParams keyword
_FLOAT_KEYS = {
    "distance_tolerance": "distance_tol",
    "distance_step": "distance_step",
    "distance_maximum": "distance_max",
    "timeout": "timeout",
    "bump_maximum": "bump_max",
    "bump_rigid": "bump_rigid",
    "mol2_score_maximum": "mol2_score_max",
    "save_limit": "save_limit",
    "electrostatic_scale": "elec_scale",
    "vdw_scale": "vdw_scale",
    "ligand_desolv_scale": "desolv_scale",
    "internal_scale": "internal_scale",
    "total_strain": "total_strain",
    "max_strain": "max_strain",
    "sim_trnstep": "sim_translation_step",
    "sim_rotstep": "sim_rotation_step",
    "sim_need_to_restart": "sim_restart_threshold",
    "sim_cnvrge": "sim_converge_tol",
    "min_cut": "min_cut",
    "sym_dist_thresh": "sym_dist_thresh",
    "max_lig_lig_vdw": "max_lig_lig_vdw",
    "scale_lig_lig_vdw": "scale_lig_lig_vdw",
}
_INT_KEYS = {
    "match_method": "match_method",
    "match_goal": "match_goal",
    "nodes_maximum": "max_nodes",
    "nodes_minimum": "min_nodes",
    "atom_minimum": "atom_min",
    "atom_maximum": "atom_max",
    "number_save": "number_save",
    "number_write": "number_write",
    "sim_itmax": "sim_max_iter",
    "iseed": "iseed",
}


def read_indock(path: Path, verbose: bool = True) -> DockParams:
    """Parse an INDOCK file into :class:`DockParams` (printed unless ``verbose=False``).

    Keywords the file leaves out take DOCK's defaults (setdef.f), e.g. no minimization.
    """
    values: dict[str, object] = {"minimize": False}
    unrecognized: list[str] = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            tokens = line.split()
            if len(tokens) < 2:
                continue
            key, arg = tokens[0], tokens[1]
            if key in _FLOAT_KEYS:
                values[_FLOAT_KEYS[key]] = float(arg)
            elif key in _INT_KEYS:
                values[_INT_KEYS[key]] = int(arg)
            elif key == "chemical_matching":
                values["chemical_matching"] = arg.lower() in ("yes", "true", "1")
            elif key == "minimize":
                values["minimize"] = arg.lower() in ("yes", "true", "1")
            elif key == "check_clashes":
                # dokw.f:307-324: an arg starting with 'n' (no) disables; anything
                # else (yes, or no arg) enables. Matches DOCK's lenient parse.
                values["check_clash"] = not arg.lower().startswith("n")
            elif key == "check_strain":
                values["check_strain"] = not arg.lower().startswith("n")
            elif key == "sym_affine_file":
                # Recorded, not followed: pyDOCK finds the operator in the dock files by
                # DOCK's name, as it does every grid (see load_dockfiles).
                values["sym_affine_file"] = arg
            elif key == "minimize_sym":
                # pyDOCK extension; see DockParams.minimize_sym
                values["minimize_sym"] = arg.lower() in ("yes", "true", "1")
            elif key == "sym_write_pair":
                # pyDOCK extension; see DockParams.sym_write_pair
                values["sym_write_pair"] = arg.lower() in ("yes", "true", "1")
            elif key == "orient_kabsch":
                # pyDOCK extension; see DockParams.orient_kabsch
                values["orient_kabsch"] = arg.lower() in ("yes", "true", "1")
            elif key == "per_atom_scores":
                # dokw.f:370-378: an arg starting with 'y' enables; else disables.
                values["per_atom_scores"] = arg.lower().startswith("y")
            else:
                unrecognized.append(key)

    values["unrecognized"] = unrecognized

    # ckparm.f clamps: nodes in [3, MAXCTR=4], min_nodes <= max_nodes.
    # _kernels.py depends on node size being 3 or 4, since original DOCK also does. Needs updating.
    max_nodes = min(max(int(values.get("max_nodes", 3)), 3), 4)
    min_nodes = min(max(int(values.get("min_nodes", 3)), 3), max_nodes)
    values["max_nodes"] = max_nodes
    values["min_nodes"] = min_nodes

    return DockParams(**values, verbose=verbose)
