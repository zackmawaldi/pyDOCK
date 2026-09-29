"""Reading DOCK's output (pydock.dock.wrapper.outdock): the OUTDOCKs of the F90 DOCK this
package builds and of a classic dock64, for the same 6 ligands, which must read the same."""
import gzip
from pathlib import Path

from pydock.dock.wrapper import make_indock, outdock

DATA = Path(__file__).resolve().parent / "data"


def read(name):
    return (DATA / name).read_text(errors="ignore")


def test_f90_and_dock64_outdock_read_the_same():
    f90, dock64 = (outdock.read_outdock(read(name)) for name in ("OUTDOCK.f90", "OUTDOCK.dock64"))
    assert outdock.is_complete(read("OUTDOCK.f90")) and outdock.is_complete(read("OUTDOCK.dock64"))
    assert len(f90) == len(dock64) == 474  # (a line per saved pose; B10 has none)
    key = lambda rows: [(r["mol"], r["name"], r["matched"], r["numscored"], r["source"]) for r in rows]
    assert key(f90) == key(dock64)  # (dock64 wraps long file names onto the next line)
    totals = [(float(a["total"]), float(b["total"])) for a, b in zip(f90, dock64) if a["status"] == "ok"]
    assert [r["status"] for r in f90] == [r["status"] for r in dock64]
    assert max(abs(a - b) for a, b in totals) <= 0.02  # (the builds round differently)
    first = f90[0]
    assert (first["name"], first["setnum"], first["matchnum"], first["total"]) == ("B100", "4", "67", "-22.86")
    assert first["source"].endswith("B100.0.N.db2")


def test_molecules_without_poses():
    rows = outdock.read_outdock(read("OUTDOCK.dock64_no_match"))
    assert [r["status"] for r in rows] == ["no_match"] * len(rows) and rows
    assert all(r.get("total") is None for r in rows)
    assert outdock.to_number("*******") is None and outdock.to_number("-1.50") == -1.5


def test_split_mol2():
    poses = outdock.split_mol2(gzip.open(DATA / "test.mol2.gz.f90", "rt").read())
    assert sorted(poses) == [1, 3, 4, 5, 6]  # (molecule 2 got no pose)
    assert poses[1].startswith("##########") and poses[1].count("@<TRIPOS>MOLECULE") == 44


def test_make_indock():
    indock = "DOCK 3.8 parameter\nligand_atom_file   x.db2\nrank_by_energy total\nprint_ligand_source_file no\n" \
             "chemgrid_file ../dockfiles/vdw.vdw\nchemgrid_file again\n"
    assert make_indock(indock, {"chemgrid_file": "/grids/vdw.vdw"}).splitlines() == [
        "DOCK 3.8 parameter",
        f"{'ligand_atom_file':<30}split_database_index",
        "rank_by_energy total",  # (passed on: an option of the F90 DOCK)
        f"{'chemgrid_file':<30}/grids/vdw.vdw",
    ]
