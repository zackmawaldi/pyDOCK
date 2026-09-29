"""Docking with both engines into the blastermaster test receptor, against reference scores
(made with the Fortran DOCK this package builds; the same to rounding on every platform).

A classic dock64 is also tested when PYDOCK_TEST_DOCK64 names one (it is not distributed).
"""
import csv
import gzip
import io
import os
from pathlib import Path

import pytest

import pydock
from pydock.dock import get_engine

TESTS_DIR = Path(__file__).resolve().parents[1]
DATA = TESTS_DIR / "dock" / "data"
CONTROLS = TESTS_DIR / "blastermaster" / "controls" / "rebuilt" / "default"
VDW_PARAMETERS = Path(pydock.__file__).parent / "prep" / "protein" / "blastermaster" / "defaults" / "vdw.parms.amb.mindock"
LIGANDS = sorted((DATA / "ligands").glob("*.db2.gz"))
TOLERANCE = 0.03  # kcal/mol: rounding (2 decimals) and floating point differences between builds


@pytest.fixture(scope="module")
def dockfiles(tmp_path_factory):
    """The test receptor's dock files, with an INDOCK without minimization (which is random)."""
    directory = tmp_path_factory.mktemp("dockfiles")
    lines = []
    for line in (CONTROLS / "INDOCK").read_text().splitlines():
        tokens = line.split()
        if tokens and tokens[0].endswith("_file") and tokens[1].startswith("../dockfiles/"):
            name = tokens[1].rsplit("/", 1)[-1]
            line = f"{tokens[0]:<30}{VDW_PARAMETERS if name == VDW_PARAMETERS.name else CONTROLS / name}"
        elif tokens and tokens[0] == "minimize":
            line = f"{'minimize':<30}no"
        lines.append(line)
    (directory / "INDOCK").write_text("\n".join(lines) + "\n")
    return directory


def reference():
    """(db2 file, rank, total) of each pose (a file can hold more than one molecule)."""
    with open(DATA / "reference_totals.csv") as f:
        return sorted((row["source"], int(row["rank"]), float(row["total"])) for row in csv.DictReader(f))


def totals(results):
    return sorted((Path(r.source).name, pose["rank"], pose["total"]) for r in results for pose in r.poses)


def check(got):
    expected = reference()
    assert [pose[:2] for pose in got] == [pose[:2] for pose in expected]
    assert max(abs(a[2] - b[2]) for a, b in zip(got, expected)) <= TOLERANCE


def test_fortran(dockfiles):
    results = get_engine("fortran", dockfiles).dock(LIGANDS)
    assert all(r.status == "ok" and r.mol2.startswith("##########") for r in results)
    check(totals(results))


def test_numba(dockfiles):
    results = list(get_engine("numba", dockfiles).dock(LIGANDS))
    assert all(r.status == "ok" and r.mol2.startswith("##########") for r in results)
    check(totals(results))


@pytest.mark.skipif(not os.environ.get("PYDOCK_TEST_DOCK64"), reason="PYDOCK_TEST_DOCK64 not set")
def test_classic_dock64(dockfiles):
    check(totals(get_engine("fortran", dockfiles, dock_exec=os.environ["PYDOCK_TEST_DOCK64"]).dock(LIGANDS)))


def test_screen_and_resume(dockfiles, tmp_path):
    out = pydock.dock.run(dockfiles, [DATA / "ligands"], tmp_path / "screen", n_jobs=2, batch_size=3)
    rows = list(csv.DictReader(io.StringIO(gzip.open(out / "scores.csv.gz", "rt").read())))
    check(sorted((Path(r["source"]).name, int(r["rank"]), float(r["total"])) for r in rows))
    assert gzip.open(out / "poses.mol2.gz", "rt").read().count("@<TRIPOS>MOLECULE") == len(rows)
    pydock.dock.run(dockfiles, [DATA / "ligands"], tmp_path / "screen", n_jobs=2, batch_size=3)  # (all done)
    assert len(gzip.open(out / "scores.csv.gz", "rt").read().splitlines()) == len(rows) + 1
