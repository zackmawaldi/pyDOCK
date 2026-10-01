"""Save docking results as they come: scores.csv.gz (a row per pose) and poses.mol2.gz.

Results are DOCK's output, OUTDOCK rows and mol2 text, as both engines give it:

    with ResultWriter("screen") as writer:
        for lig in read_db2(path):                                 # pyDOCK
            result = dock_ligand(lig, dockfiles, params)
            writer.write(result.outdock_rows(source=path), format_poses_mol2(result, lig))
        writer.write(*wrapper.dock(dockfiles_dir, db2_files))      # the Fortran DOCK
        writer.commit(["batch-1"])                                 # saved; "batch-1" is done

Each commit appends one gzip member to both files (`zcat` and pandas read them as one file)
and records the ids it completes, with both files' sizes, in progress.tsv. Reopened after a
crash, the files are cut back to their last commit, so a batch is either saved or redone, never
half-saved or saved twice; `done` tells which ids are saved.
"""
from __future__ import annotations

import csv
import gzip
import io
import os
from pathlib import Path
from typing import Iterable

COLUMNS = ("name", "source", "status", "rank", "total", "electrostatic", "van_der_waals",
           "polar_desolv", "apolar_desolv", "total_strain", "max_strain", "setnum", "matchnum",
           "matched", "numscored", "seconds")
SCORES_FILE_NAME = "scores.csv.gz"
POSES_FILE_NAME = "poses.mol2.gz"
PROGRESS_FILE_NAME = "progress.tsv"
FAILED_FILE_NAME = "failed.tsv"


class ResultWriter:
    """Appends docking results to `out_dir`/scores.csv.gz and poses.mol2.gz, resumably.

    `run_info` describes the run (e.g. the engine and dock files); resuming a directory written
    with different `run_info` is refused, so results of two setups are never mixed.
    """

    def __init__(self, out_dir, run_info: str = ""):
        self.out_dir = Path(out_dir)
        self.out_dir.mkdir(parents=True, exist_ok=True)
        self.scores_path = self.out_dir / SCORES_FILE_NAME
        self.poses_path = self.out_dir / POSES_FILE_NAME
        self.progress_path = self.out_dir / PROGRESS_FILE_NAME
        self.failed_path = self.out_dir / FAILED_FILE_NAME
        self.done: set = set()
        self._rows: list = []
        self._mol2: list = []

        header = f"# {run_info}".replace("\n", " ")
        if self.progress_path.is_file():
            self._resume(header)
        else:
            for path in (self.scores_path, self.poses_path):
                path.unlink(missing_ok=True)
            self._append(self.scores_path, _csv([COLUMNS]))
            with open(self.progress_path, "w") as f:
                f.write(f"{header}\n")
                f.write(f"\t{self.scores_path.stat().st_size}\t0\n")  # (sizes after the header)
                _sync(f)

    def _resume(self, header):
        with open(self.progress_path) as f:
            lines = f.read().splitlines()
        if lines[0] != header:
            raise ValueError(f"{self.out_dir} holds results of another run ({lines[0][2:]}); use another output directory")
        sizes = None
        for line in lines[1:]:
            fields = line.split("\t")
            if len(fields) == 3 and fields[1].isdigit() and fields[2].isdigit():
                if fields[0]:
                    self.done.add(fields[0])
                sizes = int(fields[1]), int(fields[2])
        for path, size in zip((self.scores_path, self.poses_path), sizes):
            if not path.exists():
                path.touch()
            if path.stat().st_size != size:  # (an unfinished commit: cut it off)
                os.truncate(path, size)

    def write(self, rows, mol2: str = "") -> None:
        """Buffer OUTDOCK rows (dicts, see pydock.dock.outdock) and their poses' mol2 text,
        saved by the next commit."""
        self._rows += [[_format(row.get(column)) for column in COLUMNS] for row in rows]
        if mol2:
            self._mol2.append(mol2)

    def commit(self, ids: Iterable[str] = ()) -> None:
        """Save what was written since the last commit, and mark `ids` as done."""
        self._append(self.scores_path, _csv(self._rows))
        self._append(self.poses_path, "".join(self._mol2))
        self._rows, self._mol2 = [], []
        ids = list(ids) or [""]
        sizes = f"{self.scores_path.stat().st_size}\t{self.poses_path.stat().st_size if self.poses_path.exists() else 0}"
        with open(self.progress_path, "a") as f:
            f.writelines(f"{i}\t{sizes}\n" for i in ids)
            _sync(f)
        self.done.update(i for i in ids if i)

    def fail(self, ids: Iterable[str], error: str) -> None:
        """Record that `ids` failed (they are not done: a rerun tries them again)."""
        error = " ".join(str(error).split())
        with open(self.failed_path, "a") as f:
            f.writelines(f"{i}\t{error}\n" for i in ids)

    def close(self) -> None:
        if self._rows or self._mol2:
            self.commit()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        if exc_type is None:
            self.close()
        return False

    @staticmethod
    def _append(path, text):
        with open(path, "ab") as f:
            if text:
                f.write(gzip.compress(text.encode(), compresslevel=6))
            _sync(f)


def _sync(f):
    f.flush()
    os.fsync(f.fileno())


def _csv(rows) -> str:
    buffer = io.StringIO()
    csv.writer(buffer, lineterminator="\n").writerows(rows)
    return buffer.getvalue()


def _format(value) -> str:
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.4f}".rstrip("0").rstrip(".") if value == value else ""
    return str(value)
