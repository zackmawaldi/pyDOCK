"""SymDOCK: the ligand scored against its own symmetry mate.

The public tests use the blastermaster test receptor with a made-up operator, since
SymDOCK's own test case is not public. `test_reference_case` checks against a real
symdock run and is skipped unless PYDOCK_TEST_SYMDOCK names its directory.
"""
import os
from pathlib import Path

import numpy as np
import pytest

from pydock.dock import (
    Symmetry,
    dock_ligand,
    load_dockfiles,
    outdock,
    read_affine,
    read_db2,
    read_indock,
    symmetry_vdw_pose,
)

from make_data import DATA, make_dockfiles

LIGANDS = sorted((DATA / "ligands").glob("*.db2.gz"))[:3]
TOLERANCE = 0.03  # kcal/mol, as tests/dock/test_engines.py


@pytest.fixture(scope="module")
def dockfiles(tmp_path_factory):
    return make_dockfiles(tmp_path_factory.mktemp("dockfiles"))


@pytest.fixture(scope="module")
def grids(dockfiles):
    return load_dockfiles(dockfiles, verbose=False)


@pytest.fixture(scope="module")
def params(dockfiles):
    return read_indock(dockfiles / "INDOCK", verbose=False)


def ligands():
    return [lig for path in LIGANDS for lig in read_db2(path)]


# --- the operator file -------------------------------------------------------------

AFFINE_TEXT = """\
rot_mat_row_1    -1.001    0.001    0.001
rot_mat_row_2     0.001   -1.001    0.000
rot_mat_row_3     0.001    0.000    1.000
transl_vec        300.3    300.2   -0.181
"""


def test_read_affine(tmp_path):
    path = tmp_path / "affine_transformation.txt"
    path.write_text(AFFINE_TEXT)
    sym = read_affine(path)
    # row-major, and used exactly as given: a real operator is not orthonormal
    assert sym.rotation[0, 0] == pytest.approx(-1.001)
    assert sym.rotation[2, 2] == pytest.approx(1.0)
    assert sym.translation == pytest.approx([300.3, 300.2, -0.181])
    assert np.linalg.det(sym.rotation) == pytest.approx(1.002, abs=1e-3)
    xyz = np.array([[1.0, 2.0, 3.0]])
    assert sym.apply(xyz) == pytest.approx(xyz @ sym.rotation.T + sym.translation)


def test_read_affine_rejects_unknown_tag(tmp_path):
    path = tmp_path / "affine_transformation.txt"
    path.write_text(AFFINE_TEXT.replace("transl_vec", "translation"))
    with pytest.raises(ValueError, match="unknown identifier"):
        read_affine(path)


def test_read_affine_rejects_missing_row(tmp_path):
    path = tmp_path / "affine_transformation.txt"
    path.write_text("\n".join(AFFINE_TEXT.splitlines()[:3]) + "\n")
    with pytest.raises(ValueError, match="missing"):
        read_affine(path)


def test_load_dockfiles_without_operator(grids):
    assert grids.symmetry is None  # the test receptor has no affine_transformation.txt


# --- docking -----------------------------------------------------------------------

def far_away():
    """An operator putting the mate 1000 A away: it cannot touch the ligand."""
    return Symmetry(rotation=np.eye(3), translation=np.array([1000.0, 0.0, 0.0]))


def test_distant_mate_scores_as_plain_dock(grids, params):
    """With the mate out of reach the lig-lig term vanishes and nothing is rejected, so
    every pose must come out exactly where plain DOCK 3.8 put it."""
    params = replace_params(params, max_lig_lig_vdw=1e10)
    for lig in ligands():
        plain = dock_ligand(lig, grids, params)
        sym = dock_ligand(lig, grids, params, symmetry=far_away())
        assert sym.status == plain.status == "ok"
        assert len(sym.poses) == len(plain.poses)
        for a, b in zip(plain.poses, sym.poses):
            assert (a.setnum, a.matchnum) == (b.setnum, b.matchnum)
            assert b.lig_lig_vdw == pytest.approx(0.0, abs=1e-12)
            assert b.total == pytest.approx(a.total, abs=1e-9)


def test_pose_matches_the_numpy_oracle(grids, params):
    """scoring.symmetry_vdw_pose is the readable twin of the _sym_vdw_set kernel."""
    sym_op = Symmetry(rotation=np.eye(3), translation=np.array([6.0, 0.0, 0.0]))
    params = replace_params(params, max_lig_lig_vdw=1e10, sym_dist_thresh=0.1)
    checked = 0
    for lig in ligands():
        result = dock_ligand(lig, grids, params, symmetry=sym_op)
        for pose in result.poses:
            term = symmetry_vdw_pose(pose.xyz, lig, grids, sym_op,
                                     dist_threshold=params.sym_dist_thresh,
                                     max_lig_lig_vdw=params.max_lig_lig_vdw)
            assert not term.rejected
            assert pose.lig_lig_vdw == pytest.approx(
                params.scale_lig_lig_vdw * term.energy, rel=1e-9)
            # Total is the four DOCK terms plus this one
            assert pose.total == pytest.approx(
                pose.electrostatic + pose.van_der_waals + pose.polar_desolv
                + pose.apolar_desolv + pose.lig_lig_vdw, abs=1e-9)
            checked += 1
    assert checked, "no poses scored"


def test_overlapping_mate_is_rejected(grids, params):
    """The mate on top of the ligand: every atom pair is at distance 0."""
    identity = Symmetry(rotation=np.eye(3), translation=np.zeros(3))
    result = dock_ligand(ligands()[0], grids, params, symmetry=identity)
    assert result.poses == []
    assert result.status == "symmetry_fail"


def test_scale_multiplies_the_term(grids, params):
    sym_op = Symmetry(rotation=np.eye(3), translation=np.array([6.0, 0.0, 0.0]))
    lig = ligands()[0]
    one = dock_ligand(lig, grids, replace_params(params, max_lig_lig_vdw=1e10), symmetry=sym_op)
    half = dock_ligand(lig, grids, replace_params(params, max_lig_lig_vdw=1e10,
                                                  scale_lig_lig_vdw=0.5), symmetry=sym_op)
    a = next(p for p in one.poses)
    b = next(p for p in half.poses if (p.setnum, p.matchnum) == (a.setnum, a.matchnum))
    assert b.lig_lig_vdw == pytest.approx(0.5 * a.lig_lig_vdw, rel=1e-9)


def test_indock_without_operator_is_refused(grids, params, tmp_path):
    """An INDOCK asking for SymDOCK with no operator in the dock files would silently
    score as plain DOCK; that is the one case worth refusing."""
    params = replace_params(params, sym_affine_file="../dockfiles/affine_transformation.txt")
    with pytest.raises(ValueError, match="sym_affine_file"):
        dock_ligand(ligands()[0], grids, params)


def test_write_pair_without_operator_is_refused(grids, params):
    """Same for sym_write_pair: it would quietly write monomers."""
    with pytest.raises(ValueError, match="sym_write_pair"):
        dock_ligand(ligands()[0], grids, replace_params(params, sym_write_pair=True))


def test_indock_keywords(tmp_path):
    path = tmp_path / "INDOCK"
    path.write_text("sym_affine_file   ../dockfiles/affine_transformation.txt\n"
                    "sym_dist_thresh   2.5\n"
                    "max_lig_lig_vdw   1.5\n"
                    "scale_lig_lig_vdw 0.5\n"
                    "minimize_sym      yes\n"
                    "sym_write_pair    yes\n")
    params = read_indock(path, verbose=False)
    assert params.sym_affine_file == "../dockfiles/affine_transformation.txt"
    assert (params.sym_dist_thresh, params.max_lig_lig_vdw) == (2.5, 1.5)
    assert params.scale_lig_lig_vdw == 0.5
    assert params.minimize_sym and params.sym_write_pair
    assert params.unrecognized == []


# --- output ------------------------------------------------------------------------

def test_outdock_round_trip():
    """SymDOCK's OUTDOCK line is 192 wide, with l-l_vdW in DOCK's gist column."""
    row = {"name": "LIG1", "status": "ok", "flexiblecode": "1", "matched": 4300,
           "numscored": 32600, "seconds": 1.35, "hac": 27, "setnum": 3, "matchnum": 4152,
           "rank": 1, "charge": 0.0, "electrostatic": -6.4, "lig_lig_vdw": -13.8,
           "van_der_waals": -18.82, "polar_desolv": 1.58, "apolar_desolv": -4.79,
           "total_strain": 2.1, "max_strain": 1.46, "receptor_desolv": 0.0,
           "receptor_hydrophobic": 0.0, "total": -42.21}
    line = outdock.format_line(row, 2)
    assert len(line) == outdock.SYM_POSE_LINE_LENGTH
    text = f"{outdock.SYM_HEADER}\n{line}\n"
    back = outdock.read_outdock(text)[0]
    for field, _, _ in outdock.SYM_LINE_FIELDS:
        if field in row:
            assert back[field] == pytest.approx(row[field]) if isinstance(row[field], float) \
                else back[field] == row[field]
    # a row without the term keeps DOCK 3.8's 191-wide layout
    plain = dict(row, lig_lig_vdw=None)
    assert len(outdock.format_line(plain, 2)) == outdock.POSE_LINE_LENGTH


def test_mol2_carries_the_term(grids, params):
    from pydock.dock import format_poses_mol2
    sym_op = Symmetry(rotation=np.eye(3), translation=np.array([6.0, 0.0, 0.0]))
    lig = ligands()[0]
    result = dock_ligand(lig, grids, replace_params(params, max_lig_lig_vdw=1e10), symmetry=sym_op)
    text = format_poses_mol2(result, lig)
    assert "Lig-Lig vdW" in text
    assert "Gist" in text  # SymDOCK adds a line to the mol2, it does not replace one
    assert text.index("Receptor Hydrophobic") < text.index("Lig-Lig vdW") < text.index("Total Energy")
    # plain docking writes DOCK 3.8's block
    assert "Lig-Lig vdW" not in format_poses_mol2(dock_ligand(lig, grids, params), lig)


def test_mol2_can_write_the_stacked_pair(grids, params):
    """sym_write_pair: one MOLECULE record holding the molecule and its mate."""
    from dataclasses import replace
    from pydock.dock import format_poses_mol2
    sym_op = Symmetry(rotation=np.eye(3), translation=np.array([6.0, 0.0, 0.0]))
    lig = ligands()[0]
    result = dock_ligand(lig, grids, replace_params(params, max_lig_lig_vdw=1e10), symmetry=sym_op)
    result = replace(result, poses=result.poses[:1])
    mono = format_poses_mol2(result, lig)
    pair = format_poses_mol2(result, lig, symmetry=sym_op)

    # the ########## header describes the docked copy either way; only TRIPOS grows
    assert mono.split("@<TRIPOS>MOLECULE")[0] == pair.split("@<TRIPOS>MOLECULE")[0]
    n_atoms, n_bonds = len(lig.atom_name), len(lig.bond_start)
    counts = pair.split("@<TRIPOS>MOLECULE")[1].splitlines()[2].split()
    assert (int(counts[0]), int(counts[1])) == (2 * n_atoms, 2 * n_bonds)

    rows = pair.splitlines()
    atoms = rows[rows.index("@<TRIPOS>ATOM") + 1:rows.index("@<TRIPOS>BOND")]
    bonds = rows[rows.index("@<TRIPOS>BOND") + 1:]
    assert len(atoms) == 2 * n_atoms and len(bonds) == 2 * n_bonds
    assert [int(a.split()[0]) for a in atoms] == list(range(1, 2 * n_atoms + 1))
    assert [int(b.split()[0]) for b in bonds] == list(range(1, 2 * n_bonds + 1))

    # second copy: the operator's image, in its own substructure, bonded like the first
    xyz = np.array([[float(v) for v in a.split()[2:5]] for a in atoms])
    assert xyz[:n_atoms] == pytest.approx(result.poses[0].xyz, abs=5e-5)
    assert xyz[n_atoms:] == pytest.approx(sym_op.apply(result.poses[0].xyz), abs=5e-5)
    assert {tuple(a.split()[6:8]) for a in atoms[:n_atoms]} == {("1", "LIG1")}
    assert {tuple(a.split()[6:8]) for a in atoms[n_atoms:]} == {("2", "LIG2")}
    first, second = bonds[0].split()[1:3], bonds[n_bonds].split()[1:3]
    assert [int(v) + n_atoms for v in first] == [int(v) for v in second]


# --- minimization ------------------------------------------------------------------

def test_minimize_without_sym_drops_the_term(grids, params):
    """minimizer.f:95 zeroes it: a minimized pose reports 0 and a Total without it."""
    sym_op = Symmetry(rotation=np.eye(3), translation=np.array([6.0, 0.0, 0.0]))
    params = replace_params(params, max_lig_lig_vdw=1e10, minimize=True, minimize_sym=False)
    result = dock_ligand(ligands()[0], grids, params, symmetry=sym_op)
    assert result.poses
    for pose in result.poses:
        assert pose.lig_lig_vdw == 0.0
        assert pose.total == pytest.approx(
            pose.electrostatic + pose.van_der_waals + pose.polar_desolv + pose.apolar_desolv,
            abs=1e-9)


def test_minimize_sym_keeps_the_term(grids, params):
    sym_op = Symmetry(rotation=np.eye(3), translation=np.array([6.0, 0.0, 0.0]))
    params = replace_params(params, max_lig_lig_vdw=1e10, minimize=True, minimize_sym=True)
    result = dock_ligand(ligands()[0], grids, params, symmetry=sym_op)
    assert result.poses
    for pose in result.poses:
        assert pose.total == pytest.approx(
            pose.electrostatic + pose.van_der_waals + pose.polar_desolv
            + pose.apolar_desolv + pose.lig_lig_vdw, abs=1e-9)
    assert any(pose.lig_lig_vdw != 0.0 for pose in result.poses)


# --- the reference symdock run (not public) ----------------------------------------

REFERENCE = os.environ.get("PYDOCK_TEST_SYMDOCK")


@pytest.mark.skipif(not REFERENCE, reason="PYDOCK_TEST_SYMDOCK does not name a SymDOCK run")
def test_reference_case():
    """Every pose of a real symdock run, to rounding.

    PYDOCK_TEST_SYMDOCK names a directory holding `dockfiles/` (with INDOCK and
    affine_transformation.txt), `ligands/` (the db2 files, as DOCK read them, in order)
    and `OUTDOCK` (the run to reproduce). The binary must be one whose search.f leaves
    the seed loops at match_goal, as DOCK 3.8's search.f90 does -- see 17-symdock.md.
    """
    case = Path(REFERENCE)
    grids = load_dockfiles(case / "dockfiles", verbose=False)
    params = read_indock(case / "dockfiles" / "INDOCK", verbose=False)
    assert grids.symmetry is not None
    assert not params.minimize, "the reference run must be unminimized (the simplex is random)"

    expected = [row for row in outdock.read_outdock((case / "OUTDOCK").read_text())
                if row.get("status") != "no_molecules"]
    got = []
    for path in sorted((case / "ligands").glob("*.db2*")):
        for lig in read_db2(path):
            got += dock_ligand(lig, grids, params).outdock_rows(path.name, lig)

    assert [row["name"] for row in got] == [row["name"] for row in expected]
    scored = [(a, b) for a, b in zip(expected, got) if a["status"] == "ok"]
    assert len(scored) == sum(row["status"] == "ok" for row in expected)
    for a, b in scored:
        assert b["status"] == "ok", f"{a['name']}: {b['status']}"
        # the same orientation and conformer set won, and every component agrees
        assert (b["setnum"], b["matchnum"]) == (a["setnum"], a["matchnum"]), a["name"]
        assert (b["matched"], b["numscored"]) == (a["matched"], a["numscored"]), a["name"]
        for field in ("electrostatic", "lig_lig_vdw", "van_der_waals", "polar_desolv",
                      "apolar_desolv", "total_strain", "max_strain", "total"):
            assert abs(a[field] - b[field]) <= TOLERANCE, f"{a['name']} {field}"


def replace_params(params, **changes):
    from dataclasses import replace
    return replace(params, verbose=False, **changes)
