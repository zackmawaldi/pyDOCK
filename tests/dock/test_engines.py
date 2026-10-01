"""Docking into the blastermaster test receptor with pyDOCK and the Fortran DOCK, against
reference scores (made with the Fortran DOCK this package builds; the same to rounding on every
platform). A classic dock64 is also tested when PYDOCK_TEST_DOCK64 names one (not distributed).
"""
import csv
import gzip
import io
import os
import re
import shutil
from pathlib import Path

import pytest

import pydock
from pydock.dock import dock_ligand, load_dockfiles, read_db2, read_indock, wrapper

TESTS_DIR = Path(__file__).resolve().parents[1]
DATA = TESTS_DIR / "dock" / "data"
CONTROLS = TESTS_DIR / "blastermaster" / "controls" / "rebuilt" / "default"
VDW_PARAMETERS = Path(pydock.__file__).parent / "prep" / "protein" / "blastermaster" / "defaults" / "vdw.parms.amb.mindock"
LIGANDS = sorted((DATA / "ligands").glob("*.db2.gz"))
TOLERANCE = 0.03  # kcal/mol: rounding (2 decimals) and floating point differences between builds


@pytest.fixture(scope="module")
def dockfiles(tmp_path_factory):
    """The test receptor's dock files (blastermaster's controls), with an INDOCK without
    minimization (which is random)."""
    directory = tmp_path_factory.mktemp("dockfiles")
    for name in ("trim.electrostatics.phi", "phi.size", "vdw.vdw", "vdw.bmp", "ligand.desolv.heavy",
                 "ligand.desolv.hydrogen", "matching_spheres.sph"):
        shutil.copy(CONTROLS / name, directory)
    shutil.copy(VDW_PARAMETERS, directory)
    indock = (CONTROLS / "INDOCK").read_text()
    (directory / "INDOCK").write_text(re.sub(r"(?m)^minimize\s+\S+", f"{'minimize':<30}no", indock))
    return directory


def reference():
    """(db2 file, rank, total) of each pose (a file can hold more than one molecule)."""
    with open(DATA / "reference_totals.csv") as f:
        return sorted((row["source"], int(row["rank"]), float(row["total"])) for row in csv.DictReader(f))


def totals(rows):
    return sorted((Path(row["source"]).name, int(row["rank"]), float(row["total"])) for row in rows)


def check(rows):
    got, expected = totals(rows), reference()
    assert [pose[:2] for pose in got] == [pose[:2] for pose in expected]
    assert max(abs(a[2] - b[2]) for a, b in zip(got, expected)) <= TOLERANCE


def test_pydock(dockfiles):
    grids, params = load_dockfiles(dockfiles, verbose=False), read_indock(dockfiles / "INDOCK", verbose=False)
    results = [(path, dock_ligand(lig, grids, params)) for path in LIGANDS for lig in read_db2(path)]
    assert all(result.status == "ok" for _, result in results)
    check([row for path, result in results for row in result.outdock_rows(source=path)])


def test_fortran(dockfiles, tmp_path):
    rows, mol2 = wrapper.dock(dockfiles, LIGANDS, work_dir=tmp_path)
    assert all(row["status"] == "ok" for row in rows) and mol2.count("@<TRIPOS>MOLECULE") == len(rows)
    assert (tmp_path / "OUTDOCK").is_file()  # (DOCK's files, kept in work_dir)
    check(rows)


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
