"""Scoring poses that are already placed (pydock.dock.pose): the score of a pose DOCK docked,
rescored from its coordinates, is the one DOCK reported.
"""
import csv
import gzip
import importlib.util

import pytest

from pydock.dock.pose import read_mol2, score_mol2

from make_data import DATA, make_dockfiles

TOLERANCE = 0.03  # kcal/mol, as test_engines (OUTDOCK rounds to 2 decimals)


@pytest.fixture(scope="module")
def dockfiles(tmp_path_factory):
    return make_dockfiles(tmp_path_factory.mktemp("dockfiles"))


@pytest.fixture(scope="module")
def poses(tmp_path_factory):
    """DOCK's own poses for the test ligands, as a plain mol2."""
    path = tmp_path_factory.mktemp("poses") / "poses.mol2"
    path.write_text(gzip.open(DATA / "test.mol2.gz.f90", "rt").read())
    return path


def reference_rows():
    """DOCK's rank-1 pose per molecule: (name, Total). A name can appear more than once -- a db2
    of several entries (protomers, stereoisomers) docks each as its own molecule."""
    with open(DATA / "reference_totals.csv") as f:
        return [(row["name"], float(row["total"])) for row in csv.DictReader(f)]


# the reference poses were made with number_save 3 (see make_data.py), so the mol2 holds
# three poses per molecule while reference_totals.csv lists only the best of them
POSES_PER_MOLECULE = 3


def test_read_mol2(poses):
    molecules = read_mol2(poses)
    assert len(molecules) == POSES_PER_MOLECULE * len(reference_rows())
    first = molecules[0]
    assert first["name"] and len(first["xyz"]) == len(first["element"]) and first["bonds"]


def test_read_mol2_tolerates_a_stray_byte(poses, tmp_path):
    """A byte that is no valid character (DOCK writes one into a pose header on Windows) is
    replaced, not raised on: one bad byte must not sink a file of millions of poses."""
    header, rest = poses.read_bytes().split(b"\n", 1)
    path = tmp_path / "stray.mol2"
    path.write_bytes(header + b"\x8d\n" + rest)
    assert len(read_mol2(path)) == len(read_mol2(poses))


def test_score_with_db2(dockfiles, poses):
    """Rescoring DOCK's own poses from their coordinates reproduces the scores DOCK reported.

    A pose matches every db2 entry with the same bond graph, not only the entry it was docked
    from: bond orders and stereochemistry are not compared, and a molecule's protomers and
    stereoisomers can share a name. Every match is a row of its own (as score_mol2 documents),
    so the test asks that DOCK's own number be among them, not that it be the only one.
    """
    scored = [(row["name"], row["total"])
              for db2 in sorted((DATA / "ligands").glob("*.db2.gz"))
              for row in score_mol2(dockfiles, poses, db2) if row["status"] == "ok"]
    for name, total in reference_rows():
        assert any(n == name and abs(t - total) <= TOLERANCE for n, t in scored), f"{name} {total}"


@pytest.mark.skipif(importlib.util.find_spec("msani") is None, reason="needs MolSanitizer")
def test_score_without_db2(dockfiles, poses, tmp_path):
    """Without a db2, one is built from the mol2 itself: a different AMSOL run, so the score is
    close but not identical."""
    one = tmp_path / "one.mol2"  # (one molecule: building them all is slow)
    text = poses.read_text()
    one.write_text(text[:text.index("@<TRIPOS>MOLECULE", text.index("@<TRIPOS>MOLECULE") + 1)])
    rows = [row for row in score_mol2(dockfiles, one, conformers=1) if row["status"] == "ok"]
    assert len(rows) == 1
    assert abs(rows[0]["total"] - reference_rows()[0][1]) < 3.0
