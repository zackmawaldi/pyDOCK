"""Save docking results as they come: scores.csv.gz (a row per pose), poses.mol2.gz, and, if
asked, OUTDOCK (DOCK's own format, for the tools that read it).

Results are DOCK's output, OUTDOCK rows and mol2 text, as both engines give it:

    with ResultWriter("screen") as writer:
        for lig in read_db2(path):                                 # pyDOCK
            result = dock_ligand(lig, dockfiles, params)
            writer.write(result.outdock_rows(path, lig), format_poses_mol2(result, lig))
        writer.write(*wrapper.dock(dockfiles_dir, db2_files))      # the Fortran DOCK
        writer.commit(["batch-1"])                                 # saved; "batch-1" is done

Each commit appends to every file (one gzip member to each .gz: `zcat` and pandas read them as
one file) and records the ids it completes, with the files' sizes, in progress.tsv. Reopened
after a crash, the files are cut back to their last commit, so a batch is either saved or
redone, never half-saved or saved twice; `done` tells which ids are saved.
"""
from __future__ import annotations

import csv
import gzip
import io
import os
from pathlib import Path
from typing import Iterable

from pydock.dock.outdock import HEADER, SYM_HEADER, end_lines, format_line

COLUMNS = ("name", "source", "status", "rank", "total", "electrostatic", "van_der_waals",
           "polar_desolv", "apolar_desolv", "lig_lig_vdw", "total_strain", "max_strain",
           "setnum", "matchnum", "matched", "numscored", "seconds")  # (lig_lig_vdw: SymDOCK only)
SCORES_FILE_NAME = "scores.csv.gz"
POSES_FILE_NAME = "poses.mol2.gz"
OUTDOCK_FILE_NAME = "OUTDOCK"
PROGRESS_FILE_NAME = "progress.tsv"
FAILED_FILE_NAME = "failed.tsv"


class ResultWriter:
    """Appends docking results to `out_dir`/scores.csv.gz, poses.mol2.gz and (with `outdock`)
    OUTDOCK, resumably.

    `run_info` describes the run (e.g. the engine and dock files); resuming a directory written
    with different `run_info` is refused, so results of two setups are never mixed. With
    `poses=False`, mol2 text is dropped and no poses.mol2.gz is made (scores only).
    """

    def __init__(self, out_dir, run_info: str = "", *, outdock: bool = False, poses: bool = True,
                 symmetry: bool | None = None):
        self.out_dir = Path(out_dir)
        self.out_dir.mkdir(parents=True, exist_ok=True)
        names = [SCORES_FILE_NAME] + ([POSES_FILE_NAME] if poses else []) + ([OUTDOCK_FILE_NAME] if outdock else [])
        self.paths = [self.out_dir / name for name in names]
        self._poses = names.index(POSES_FILE_NAME) if poses else None  # (indices in paths and _texts)
        self._outdock = names.index(OUTDOCK_FILE_NAME) if outdock else None
        self.progress_path = self.out_dir / PROGRESS_FILE_NAME
        self.failed_path = self.out_dir / FAILED_FILE_NAME
        self.done: set = set()
        self.molecules = 0  # (numbered in OUTDOCK, across commits)
        self._texts = [[] for _ in self.paths]  # (to append to each file at the next commit)
        self._source = None  # (OUTDOCK's current db2 file)
        # Which OUTDOCK layout this run writes: SymDOCK's 192-wide line with l-l_vdW, or
        # DOCK 3.8's. `symmetry` says so outright (screen.run knows from the dock files);
        # left None it is taken from the first rows, which is right unless they happen to
        # be all failures -- those carry no lig_lig_vdw to go on.
        self._symmetry = symmetry
        self._need_outdock_header = False

        header = f"# {run_info} outdock={outdock}{'' if poses else ' poses=False'}".replace("\n", " ")
        if self.progress_path.is_file():
            self._resume(header)
        else:
            for path in self.paths:
                path.unlink(missing_ok=True)
            self._texts[0].append(_csv([COLUMNS]))
            self._need_outdock_header = outdock
            self.progress_path.write_text(f"{header}\n", encoding="utf-8")
            self.commit()

    def _resume(self, header):
        lines = self.progress_path.read_text(encoding="utf-8").splitlines()
        if lines[0] != header:
            raise ValueError(f"{self.out_dir} holds results of another run ({lines[0][2:]}); use another output directory")
        for line in lines[1:]:
            fields = line.split("\t")  # (id, the files' sizes, molecules)
            if len(fields) == len(self.paths) + 2 and all(field.isdigit() for field in fields[1:]):
                *sizes, self.molecules = map(int, fields[1:])
                if fields[0]:
                    self.done.add(fields[0])
        for path, size in zip(self.paths, sizes):
            path.touch()
            if path.stat().st_size != size:  # (an unfinished commit: cut it off)
                os.truncate(path, size)

    def write(self, rows, mol2: str = "") -> None:
        """Buffer OUTDOCK rows (dicts, see pydock.dock.outdock) and their poses' mol2 text,
        saved by the next commit."""
        self._texts[0].append(_csv([[_format(row.get(column)) for column in COLUMNS] for row in rows]))
        if self._poses is not None:
            self._texts[self._poses].append(mol2)
        if self._outdock is not None:
            if self._need_outdock_header and rows:
                sym = (self._symmetry if self._symmetry is not None
                       else any(row.get("lig_lig_vdw") is not None for row in rows))
                self._texts[self._outdock].append((SYM_HEADER if sym else HEADER) + "\n")
                self._need_outdock_header = False
            self._texts[self._outdock] += [line + "\n" for row in rows for line in self._outdock_lines(row)]

    def _outdock_lines(self, row):
        if row.get("source") != self._source:  # (as DOCK notes it opens each db2 file)
            if self._source is not None:
                yield f" close the file: {self._source}"
            self._source = row.get("source")
            yield f" open the file: {self._source}"
        if row["status"] not in ("skipped", "no_molecules"):
            self.molecules += row.get("rank") in (None, 1)  # (a molecule's first line)
        if row["status"] != "no_molecules":
            yield format_line(row, self.molecules)

    def commit(self, ids: Iterable[str] = ()) -> None:
        """Save what was written since the last commit, and mark `ids` as done."""
        for path, texts in zip(self.paths, self._texts):
            _append(path, "".join(texts))
            texts.clear()
        numbers = "\t".join([str(path.stat().st_size) for path in self.paths] + [str(self.molecules)])
        with open(self.progress_path, "a", encoding="utf-8") as f:
            f.writelines(f"{i}\t{numbers}\n" for i in list(ids) or [""])
            _sync(f)
        self.done.update(i for i in ids if i)

    def finish(self, seconds: float = 0.0) -> None:
        """End OUTDOCK as DOCK does when a run is complete (a rerun takes the end back off)."""
        if self._outdock is not None:
            if self._source is not None:
                self._texts[self._outdock].append(f" close the file: {self._source}\n")
            _append(self.paths[self._outdock], "".join(self._texts[self._outdock]) + end_lines(seconds))
            self._texts[self._outdock].clear()

    def fail(self, ids: Iterable[str], error: str) -> None:
        """Record that `ids` failed (they are not done: a rerun tries them again)."""
        error = " ".join(str(error).split())
        with open(self.failed_path, "a", encoding="utf-8") as f:
            f.writelines(f"{i}\t{error}\n" for i in ids)

    def close(self) -> None:
        if any(any(texts) for texts in self._texts):
            self.commit()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        if exc_type is None:
            self.close()
        return False


def _append(path, text):
    """Append text to a file (as one gzip member to a .gz file), and sync it to disk."""
    with open(path, "ab") as f:
        if text:
            f.write(gzip.compress(text.encode(), compresslevel=6) if path.suffix == ".gz" else text.encode())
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
