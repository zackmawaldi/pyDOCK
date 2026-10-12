"""Saving results resumably (pydock.util.writer)."""
import csv
import gzip
import io

import pytest

from pydock.dock import outdock
from pydock.util.writer import ResultWriter


def rows(name, total=None):
    """A molecule's OUTDOCK rows (a pose, or none)."""
    molecule = {"name": name, "source": f"{name}.db2", "status": "ok" if total is not None else "no_match", "seconds": 0.5}
    return [{**molecule, "rank": 1, "total": total, "setnum": 3}] if total is not None else [molecule]


def mol2(name):
    return f"@<TRIPOS>MOLECULE\n{name}\n"


def saved(out_dir):
    return list(csv.DictReader(io.StringIO(gzip.open(out_dir / "scores.csv.gz", "rt").read())))


def test_write_commit_resume(tmp_path):
    with ResultWriter(tmp_path, "run A") as writer:
        writer.write(rows("a", -10.123456), mol2("a"))
        writer.write(rows("b"))
        writer.commit(["source-1"])
    assert [(r["name"], r["status"], r["total"], r["setnum"]) for r in saved(tmp_path)] == \
        [("a", "ok", "-10.1235", "3"), ("b", "no_match", "", "")]

    writer = ResultWriter(tmp_path, "run A")
    assert writer.done == {"source-1"}
    writer.write(rows("c", -5.0), mol2("c"))
    writer.commit(["source-2"])
    assert [r["name"] for r in saved(tmp_path)] == ["a", "b", "c"]
    assert gzip.open(tmp_path / "poses.mol2.gz", "rt").read().count("@<TRIPOS>MOLECULE") == 2

    with pytest.raises(ValueError):  # (results of another setup are never mixed in)
        ResultWriter(tmp_path, "run B")


def test_unfinished_commit_is_cut_off(tmp_path):
    with ResultWriter(tmp_path, "run") as writer:
        writer.write(rows("a", -1.0))
        writer.commit(["source-1"])
    with open(tmp_path / "scores.csv.gz", "ab") as f:  # (a crash while appending)
        f.write(gzip.compress(b"half,a,row")[:10])
    writer = ResultWriter(tmp_path, "run")
    assert writer.done == {"source-1"}
    assert [r["name"] for r in saved(tmp_path)] == ["a"]


def test_outdock(tmp_path):
    with ResultWriter(tmp_path, "run", outdock=True) as writer:
        writer.write(rows("a", -10.0) + rows("b"))
        writer.commit(["source-1"])
    writer = ResultWriter(tmp_path, "run", outdock=True)  # (resumed: numbering goes on)
    writer.write(rows("c", -5.0))
    writer.commit(["source-2"])
    writer.finish(1.5)
    text = (tmp_path / "OUTDOCK").read_text()
    assert [(row["mol"], row["name"], row["status"]) for row in outdock.read_outdock(text)] == \
        [(1, "a", "ok"), (2, "b", "no_match"), (3, "c", "ok")]
    assert outdock.is_complete(text) and text.splitlines()[0] == outdock.HEADER


def test_scores_only(tmp_path):
    with ResultWriter(tmp_path, "run", outdock=True, poses=False) as writer:
        writer.write(rows("a", -1.0), mol2("a"))
        writer.commit(["source-1"])
    with open(tmp_path / "scores.csv.gz", "ab") as f:  # (a crash while appending)
        f.write(gzip.compress(b"half,a,row")[:10])
    writer = ResultWriter(tmp_path, "run", outdock=True, poses=False)
    writer.write(rows("b", -2.0), mol2("b"))
    writer.commit(["source-2"])
    writer.finish(1.0)
    assert writer.done == {"source-1", "source-2"} and [r["name"] for r in saved(tmp_path)] == ["a", "b"]
    assert not (tmp_path / "poses.mol2.gz").exists()
    assert [row["name"] for row in outdock.read_outdock((tmp_path / "OUTDOCK").read_text())] == ["a", "b"]
    with pytest.raises(ValueError):  # (a run with poses cannot resume it)
        ResultWriter(tmp_path, "run", outdock=True)
