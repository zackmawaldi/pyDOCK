"""Docking into the blastermaster test receptor with pyDOCK and the Fortran DOCK, against
reference scores (made with the Fortran DOCK this package builds; the same to rounding on every
platform). A classic dock64 is also tested when PYDOCK_TEST_DOCK64 names one (not distributed).
"""
import csv
import gzip
import importlib.util
import io
import os
from pathlib import Path

import pytest

import pydock
from pydock.dock import dock_ligand, load_dockfiles, read_db2, read_indock, wrapper

from make_data import DATA, make_dockfiles

LIGANDS = sorted((DATA / "ligands").glob("*.db2.gz"))
TOLERANCE = 0.03  # kcal/mol: rounding (2 decimals) and floating point differences between builds


@pytest.fixture(scope="module")
def dockfiles(tmp_path_factory):
    return make_dockfiles(tmp_path_factory.mktemp("dockfiles"))


def reference():
    """(db2 file, rank, total) of each pose (a file can hold more than one molecule)."""
    with open(DATA / "reference_totals.csv") as f:
        return sorted((row["source"], int(row["rank"]), float(row["total"])) for row in csv.DictReader(f))


def totals(rows):
    rows = list(rows)  # (callers pass generators, and this reads them twice)
    # a row with no rank is a molecule the engine saved no pose for; its status says why, and
    # saying so -- with the sources that did give poses, to show how DOCK spelled them -- beats
    # the KeyError that reading its rank would raise
    without = [row for row in rows if not row.get("rank")]
    assert not without, (f"no pose saved for: {without}\n"
                         f"poses came from: {sorted({str(row['source']) for row in rows if row.get('rank')})}")
    return sorted((Path(row["source"]).name, int(row["rank"]), float(row["total"])) for row in rows)


def check(rows, expected=None):
    got, expected = totals(rows), expected or reference()
    assert [pose[:2] for pose in got] == [pose[:2] for pose in expected]
    assert max(abs(a[2] - b[2]) for a, b in zip(got, expected)) <= TOLERANCE


def test_pydock(dockfiles):
    grids, params = load_dockfiles(dockfiles, verbose=False), read_indock(dockfiles / "INDOCK", verbose=False)
    results = [(path, dock_ligand(lig, grids, params)) for path in LIGANDS for lig in read_db2(path)]
    assert all(result.status == "ok" for _, result in results)
    check([row for path, result in results for row in result.outdock_rows(source=path)])


def test_fortran(dockfiles, tmp_path, monkeypatch):
    monkeypatch.chdir(dockfiles.parent)  # (dock files given relative to here, as on the command line)
    rows, mol2 = wrapper.dock(dockfiles.name, LIGANDS, work_dir=tmp_path)
    assert all(row["status"] == "ok" for row in rows) and mol2.count("@<TRIPOS>MOLECULE") == len(rows)
    assert (tmp_path / "OUTDOCK").is_file()  # (DOCK's files, kept in work_dir)
    check(rows)


@pytest.mark.skipif(importlib.util.find_spec("msani") is None, reason="needs MolSanitizer (the ligand extra)")
def test_built_ligand(dockfiles, tmp_path):
    """A ligand MolSanitizer built (pydock.ligand) docks, the same with both engines."""
    db2 = pydock.ligand.build("CC(=O)Nc1ccc(O)cc1", tmp_path / "apap.db2")
    grids, params = load_dockfiles(dockfiles, verbose=False), read_indock(dockfiles / "INDOCK", verbose=False)
    results = [dock_ligand(lig, grids, params) for lig in read_db2(db2)]
    assert results and all(result.status == "ok" for result in results)
    rows, _ = wrapper.dock(dockfiles, [db2], work_dir=tmp_path / "fortran")
    check(rows, totals(row for result in results for row in result.outdock_rows(source=db2)))


@pytest.mark.skipif(not os.environ.get("PYDOCK_TEST_DOCK64"), reason="PYDOCK_TEST_DOCK64 not set")
def test_classic_dock64(dockfiles):
    check(wrapper.dock(dockfiles, LIGANDS, dock_exec=os.environ["PYDOCK_TEST_DOCK64"])[0])


@pytest.mark.parametrize("engine", ["numba", "fortran"])
def test_screen_and_resume(dockfiles, tmp_path, engine):
    out = pydock.dock.run(dockfiles, [DATA / "ligands"], tmp_path / "screen", engine=engine, n_jobs=2, batch_size=3)
    rows = list(csv.DictReader(io.StringIO(gzip.open(out / "scores.csv.gz", "rt").read())))
    check(rows)
    assert gzip.open(out / "poses.mol2.gz", "rt").read().count("@<TRIPOS>MOLECULE") == len(rows)
    pydock.dock.run(dockfiles, [DATA / "ligands"], tmp_path / "screen", engine=engine, n_jobs=2)  # (all done)
    assert len(gzip.open(out / "scores.csv.gz", "rt").read().splitlines()) == len(rows) + 1


@pytest.mark.parametrize("engine", ["numba", "fortran"])
def test_screen_without_poses(dockfiles, tmp_path, engine):
    out = pydock.dock.run(dockfiles, [DATA / "ligands"], tmp_path / "screen", engine=engine, n_jobs=2, batch_size=3,
                          poses=False)
    check(list(csv.DictReader(io.StringIO(gzip.open(out / "scores.csv.gz", "rt").read()))))  # (every molecule's row)
    assert not (out / "poses.mol2.gz").exists()
    with pytest.raises(ValueError):  # (a run with poses would leave poses.mol2.gz incomplete)
        pydock.dock.run(dockfiles, [DATA / "ligands"], tmp_path / "screen", engine=engine, n_jobs=2)
