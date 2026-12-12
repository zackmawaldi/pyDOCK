"""Score poses that are already placed: DOCK's energy of the exact coordinates in a mol2, with
no matching, no conformer search and no minimization.

    from pydock.dock import score_mol2
    rows = score_mol2("bm/dockfiles", "pose.mol2")                 # charges built with MolSanitizer
    rows = score_mol2("bm/dockfiles", "pose.mol2", db2="lig.db2")  # or taken from a db2 you have

DOCK scores an atom, not an element: it needs each atom's vdW type, partial charge and polar and
apolar desolvation, which live in a db2, not in a mol2. So either a db2 is given, or one is built
from the mol2's own structure with MolSanitizer (`pydock.prep.ligand`, which runs AMSOL), and its
per-atom properties are carried onto the mol2's coordinates. The atoms are paired by matching the
two bond graphs, so atom names and atom order need not agree -- but the molecules must, hydrogens
included, since every atom contributes to the score.

A db2 built here is a *different* AMSOL run from the one that built the ligand originally, so its
charges differ a little: expect about a kcal/mol against the db2 the pose was docked from. Pass
that db2 as `db2=` to reproduce DOCK's own number exactly.
"""
from __future__ import annotations

import gzip
import logging
from pathlib import Path

import numpy as np

logger = logging.getLogger(__name__)

# what a row carries, in order (the CSV's columns)
COLUMNS = ("name", "entry", "status", "electrostatic", "van_der_waals", "polar_desolv",
           "apolar_desolv", "total")


def read_mol2(path) -> list[dict]:
    """Each molecule of a mol2 (or .mol2.gz): name, element per atom, coordinates, bonds.

    Enough to pair the atoms with a db2's and score them; DOCK's own pose headers (the
    `##########` lines :func:`pydock.dock.iter_poses` reads) are comments here, and ignored.
    """
    molecules: list[dict] = []
    section = None
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:  # (not the locale's)
        for line in f:
            if line.startswith("#"):
                continue
            if line.startswith("@<TRIPOS>"):
                section = line.split()[0]
                if section == "@<TRIPOS>MOLECULE":
                    molecules.append({"name": next(f).split()[0], "element": [], "xyz": [],
                                      "bonds": [], "bond_type": []})
                continue
            fields = line.split()
            if not fields or not molecules:
                continue
            if section == "@<TRIPOS>ATOM" and len(fields) >= 6:  # number, name, x, y, z, type, ...
                molecules[-1]["element"].append(fields[5].split(".")[0].capitalize())
                molecules[-1]["xyz"].append(fields[2:5])
            elif section == "@<TRIPOS>BOND" and len(fields) >= 4:  # number, atom, atom, type
                molecules[-1]["bonds"].append((int(fields[1]) - 1, int(fields[2]) - 1))
                molecules[-1]["bond_type"].append(fields[3])
    for molecule in molecules:
        molecule["xyz"] = np.array(molecule["xyz"], dtype=float)
    return molecules


def _graph(elements, bonds, types):
    from networkx import Graph

    graph = Graph()
    graph.add_nodes_from((i, {"element": e}) for i, e in enumerate(elements))
    graph.add_edges_from((i, j, {"type": str(t).lower()}) for (i, j), t in zip(bonds, types)
                         if i < len(elements) and j < len(elements))
    return graph


def _atom_map(lig, molecule) -> list | None:
    """How the db2 entry `lig`'s atoms sit in `molecule`'s, as a db2-ordered list of mol2 indices
    (None if they are not the same molecule).

    Bond types are compared as well as elements. Matching on elements alone is not safe: a
    molecule can have an element-and-connectivity symmetry that its bond orders break, and
    mapping an atom onto such a twin swaps two different charges and quietly changes the score.

    A mol2 DOCK wrote lists the atoms in the db2's own order, so the identity is tried first --
    it is the common case (rescoring DOCK's poses), and it is exact.
    """
    from networkx.algorithms.isomorphism import GraphMatcher

    elements = [str(s).split(".")[0].capitalize() for s in lig.sybyl]
    if len(elements) != len(molecule["element"]):
        return None  # (not the same molecule: a mol2 without its hydrogens, say)
    bonds = ([] if lig.bond_start is None
             else list(zip((lig.bond_start - 1).tolist(), (lig.bond_end - 1).tolist())))
    db2 = _graph(elements, bonds, [] if lig.bond_start is None else lig.bond_type)
    mol2 = _graph(molecule["element"], molecule["bonds"],
                  molecule.get("bond_type", ["" for _ in molecule["bonds"]]))
    same_element = lambda a, b: a["element"] == b["element"]
    same_bond = lambda a, b: a["type"] == b["type"]

    identity = list(range(len(elements)))
    if elements == list(molecule["element"]) and _is_isomorphism(db2, mol2, identity, same_bond):
        return identity
    for edge_match in (same_bond, None):  # (bond types first; a mol2 may write them differently)
        match = next(GraphMatcher(db2, mol2, node_match=same_element,
                                  edge_match=edge_match).isomorphisms_iter(), None)
        if match is not None:
            if edge_match is None:
                logger.warning(f"{lig.name}: the mol2's bond types do not match the db2's, so the "
                               f"atoms were paired on elements and connectivity alone. Check the "
                               f"score if the molecule is symmetric.")
            return [match[i] for i in range(len(match))]
    return None


def _is_isomorphism(db2, mol2, mapping, same_bond) -> bool:
    """Whether `mapping` (db2 atom -> mol2 atom) carries every db2 bond onto a mol2 bond of the
    same type, and the two have the same number of bonds."""
    if db2.number_of_edges() != mol2.number_of_edges():
        return False
    for i, j, data in db2.edges(data=True):
        other = mol2.get_edge_data(mapping[i], mapping[j])
        if other is None or not same_bond(data, other):
            return False
    return True


def _smiles(molecule, path):
    """The mol2 molecule as SMILES, for MolSanitizer to build (RDKit comes with it)."""
    try:
        from rdkit import Chem
    except ImportError as e:  # (MolSanitizer installs RDKit; see pydock.prep.ligand)
        raise ImportError("Scoring a pose without a db2 needs MolSanitizer (for AMSOL charges) "
                          "and RDKit: pip install molsanitizer") from e
    from rdkit import RDLogger

    RDLogger.DisableLog("rdApp.*")  # (its mol2 reader warns about DOCK's `fake` substructures)
    mol = Chem.MolFromMol2File(str(path), removeHs=False)
    if mol is None:
        raise ValueError(f"{path}: RDKit could not read this mol2 (pass a db2 with db2= instead)")
    return Chem.MolToSmiles(mol)


def score_mol2(dockfiles, mol2, db2=None, *, indock=None, conformers=1) -> list[dict]:
    """DOCK's score of every pose in `mol2`, as it is placed, in the dock files `dockfiles`.

    `db2` gives the atoms' DOCK properties (vdW type, charge, desolvation); without one, a db2
    is built from the mol2's own structure with MolSanitizer, as given (no neutralizing,
    tautomers or protonation), `conformers` of them (they are discarded: only the per-atom
    properties are used). `indock` (default: `dockfiles`/INDOCK) supplies the score scales.

    Returns a row per molecule and matching db2 entry, keyed by :data:`COLUMNS`: the four
    components and their total in kcal/mol, or a `status` saying why there is no score.
    """
    from .pyDOCK import load_dockfiles, read_db2, read_indock, score_pose
    from .pyDOCK.sampling import grid_limits

    dockfiles_dir = Path(dockfiles)
    grids = load_dockfiles(dockfiles_dir, verbose=False)
    indock_path = Path(indock or dockfiles_dir / "INDOCK")
    params = read_indock(indock_path, verbose=False)
    box_min, box_max = grid_limits(grids)

    molecules = read_mol2(mol2)
    if not molecules:
        raise ValueError(f"{mol2}: no molecule in this mol2")
    if db2 is None:
        from ..prep import ligand as ligand_build

        built = Path(mol2).with_suffix(".built.db2")
        logger.info(f"No db2 given: building {built} from {mol2} with MolSanitizer (AMSOL "
                    f"charges). Pass it as db2= to score another pose of it without rebuilding.")
        db2 = ligand_build.build([_smiles(m, mol2) for m in molecules], built, as_is=True,
                                 config={"numconfs": conformers})
    ligands = read_db2(Path(db2))

    rows = []
    for molecule in molecules:
        scored = 0
        for number, lig in enumerate(ligands, 1):
            mapping = _atom_map(lig, molecule)
            if mapping is None:
                continue  # (another molecule of the db2, or another protomer)
            scored += 1
            row = {"name": molecule["name"], "entry": number, "status": "ok"}
            xyz = molecule["xyz"][mapping]  # (in the db2's atom order)
            if (xyz < box_min).any() or (xyz > box_max).any():
                rows.append({**row, "status": "outside_grids"})
                continue
            score = score_pose(xyz, lig, grids)
            terms = {"electrostatic": score.electrostatic * params.elec_scale,
                     "van_der_waals": score.van_der_waals * params.vdw_scale,
                     "polar_desolv": score.polar_desolv * params.desolv_scale,
                     "apolar_desolv": score.apolar_desolv * params.desolv_scale}
            rows.append({**row, **terms, "total": sum(terms.values())})
        if not scored:
            rows.append({"name": molecule["name"], "entry": None,
                         "status": "no_matching_db2_entry"})
    return rows
