"""Saving results resumably (pydock.util.writer)."""
import csv
import gzip
import io

import pytest

from pydock.dock.engine import LigandResult
from pydock.util.writer import ResultWriter


def result(name, total=None):
    poses = [] if total is None else [{"rank": 1, "total": total, "setnum": 3}]
    return LigandResult(name, "ok" if poses else "no_match", poses=poses,
                        mol2=f"@<TRIPOS>MOLECULE\n{name}\n" if poses else "", source=f"{name}.db2", seconds=0.5)


def rows(out_dir):
    return list(csv.DictReader(io.StringIO(gzip.open(out_dir / "scores.csv.gz", "rt").read())))


def test_write_commit_resume(tmp_path):
    with ResultWriter(tmp_path, "run A") as writer:
        writer.write(result("a", -10.123456))
        writer.write(result("b"))
        writer.commit(["source-1"])
    assert [(r["name"], r["status"], r["total"], r["setnum"]) for r in rows(tmp_path)] == \
        [("a", "ok", "-10.1235", "3"), ("b", "no_match", "", "")]

    writer = ResultWriter(tmp_path, "run A")
    assert writer.done == {"source-1"}
    writer.write(result("c", -5.0))
    writer.commit(["source-2"])
    assert [r["name"] for r in rows(tmp_path)] == ["a", "b", "c"]
    assert gzip.open(tmp_path / "poses.mol2.gz", "rt").read().count("@<TRIPOS>MOLECULE") == 2

    with pytest.raises(ValueError):  # (results of another setup are never mixed in)
        ResultWriter(tmp_path, "run B")


def test_unfinished_commit_is_cut_off(tmp_path):
    with ResultWriter(tmp_path, "run") as writer:
        writer.write(result("a", -1.0))
        writer.commit(["source-1"])
    with open(tmp_path / "scores.csv.gz", "ab") as f:  # (a crash while appending)
        f.write(gzip.compress(b"half,a,row")[:10])
    writer = ResultWriter(tmp_path, "run")
    assert writer.done == {"source-1"}
    assert [r["name"] for r in rows(tmp_path)] == ["a"]
