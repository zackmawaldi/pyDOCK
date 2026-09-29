"""Run a compiled DOCK 3.8: the F90 version this package ships, or a classic dock64.

The wrapper follows the classic DOCK's rules, and the F90 version this package builds reads
and writes the same (its OUTDOCK was made to match dock64's), so either runs the same way:
  * file paths of at most 80 characters (longer ones are linked to under a short name)
  * OUTDOCK read as dock64 writes it (outdock.py)
  * DOCK exits with status 0 even when it stops on an error, so OUTDOCK is checked instead
The INDOCK is passed on as it is, except for the file paths and two output-only keywords the
wrapper sets itself (OUTPUT_KEYWORDS). F90-only options such as `rank_by_energy` work with
the F90 version; dock64 stops on them, as on any keyword it does not know.
"""
from __future__ import annotations

import gzip
import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Sequence

from ..engine import POSE_FIELDS, LigandResult, find_indock, resolve_dockfiles
from . import outdock

MAX_PATH_LENGTH = 80  # (characters of a file path the classic DOCK reads)
# F90-only keywords about what OUTDOCK shows: left to their defaults, which the wrapper reads
OUTPUT_KEYWORDS = ("print_ligand_source_file", "print_percent_screened")


def find_dock_exec(path=None) -> Path:
    """The DOCK executable to run: `path`, else $PYDOCK_DOCK_EXEC, else the one this package
    ships, else a `dock` on the PATH."""
    for candidate in (path, os.environ.get("PYDOCK_DOCK_EXEC")):
        if candidate:
            candidate = Path(candidate).expanduser()
            if not candidate.is_file():
                raise FileNotFoundError(f"DOCK executable not found: {candidate}")
            return candidate.resolve()
    from pydock.util.programs import program_path
    try:
        return Path(program_path("dock"))
    except FileNotFoundError:
        pass
    found = shutil.which("dock")
    if found:
        return Path(found)
    raise FileNotFoundError("no DOCK executable: this install has none, and no `dock` is on the PATH "
                            "(pass one, or set PYDOCK_DOCK_EXEC)")


def make_indock(indock_text: str, files: dict) -> str:
    """The INDOCK to run with: the dock files at the paths in `files`, ligands from
    split_database_index, poses to test.mol2.gz. Keywords are changed or dropped, never added."""
    lines, seen = [], set()
    for line in indock_text.splitlines():
        tokens = line.split()
        keyword = tokens[0] if tokens and not tokens[0].startswith("#") else None
        if keyword in seen or keyword in OUTPUT_KEYWORDS:
            continue  # (DOCK would read the first of two)
        seen.add(keyword)
        if keyword in files:
            line = f"{keyword:<30}{files[keyword]}"
        elif keyword == "ligand_atom_file":
            line = f"{keyword:<30}split_database_index"
        elif keyword == "output_file_prefix":
            line = f"{keyword:<30}test."
        lines.append(line)
    return "\n".join(lines) + "\n"


class FortranEngine:
    """Runs a DOCK executable on each batch of db2 files, in a temporary directory, and reads
    its OUTDOCK and test.mol2.gz."""
    name = "fortran"

    def __init__(self, dockfiles, indock=None, dock_exec=None):
        indock = find_indock(dockfiles, indock)
        self.dock_exec = find_dock_exec(dock_exec)
        self.indock_text = indock.read_text()
        self.dockfiles = resolve_dockfiles(dockfiles, indock)

    def dock(self, db2_paths: Sequence[Path]) -> list:
        with tempfile.TemporaryDirectory(prefix="pydock_dock_") as work_dir:
            files = {key: short_path(path, work_dir, "dockfiles") for key, path in self.dockfiles.items()}
            names = {}  # (the name DOCK is given for each db2 file -> the file)
            for i, path in enumerate(db2_paths):
                path = os.path.abspath(path)
                names[short_path(path, work_dir, "ligands", f"{i:05d}")] = path
            with open(os.path.join(work_dir, "split_database_index"), "w") as f:
                f.writelines(f"{name}\n" for name in names)
            with open(os.path.join(work_dir, "INDOCK"), "w") as f:
                f.write(make_indock(self.indock_text, files))

            proc = subprocess.run([str(self.dock_exec), "INDOCK"], cwd=work_dir, capture_output=True, text=True)
            outdock_path = os.path.join(work_dir, "OUTDOCK")
            text = open(outdock_path, errors="ignore").read() if os.path.isfile(outdock_path) else ""
            if proc.returncode != 0 or not outdock.is_complete(text) or outdock.errors(text):
                problem = outdock.errors(text) or (proc.stderr or text).strip().splitlines()[-5:]
                raise RuntimeError(f"DOCK ({self.dock_exec}) failed: " + " | ".join(problem))
            mol2_path = os.path.join(work_dir, "test.mol2.gz")
            mol2 = gzip.open(mol2_path, "rt").read() if os.path.isfile(mol2_path) else ""

        return self._results(outdock.read_outdock(text), outdock.split_mol2(mol2), names)

    @staticmethod
    def _results(rows, mol2_by_number, names) -> list:
        """One LigandResult per molecule of OUTDOCK (whose pose lines come one after another)."""
        results, last_number = [], None
        for row in rows:
            source = names.get(row.get("source"), row.get("source") or "")
            if row["status"] == "no_molecules":
                results.append(LigandResult(Path(source).name, "no_molecules", source=source))
                continue
            number = int(row["mol"])
            if number != last_number:
                results.append(LigandResult(
                    name=row["name"], status=row["status"], source=source,
                    matched=outdock.to_number(row["matched"]), numscored=outdock.to_number(row["numscored"]),
                    seconds=outdock.to_number(row["seconds"]), mol2=mol2_by_number.get(number, ""),
                ))
                last_number = number
            if row["status"] == "ok":
                results[-1].poses.append({name: outdock.to_number(row[name]) for name in POSE_FIELDS})
        return results


def short_path(path, work_dir, subdir, name=None) -> str:
    """`path` if DOCK can read it all, else a link to it (or, where links are not allowed, a
    copy) in `work_dir`/`subdir`, named `name` (default: the file's name), returned as a path
    relative to `work_dir`, where DOCK runs."""
    path = str(path)
    if len(path) <= MAX_PATH_LENGTH:
        return path
    name = name + "".join(Path(path).suffixes[-2:]) if name else Path(path).name
    os.makedirs(os.path.join(work_dir, subdir), exist_ok=True)
    try:
        os.symlink(path, os.path.join(work_dir, subdir, name))
    except OSError:  # (e.g. Windows without the right to make links)
        shutil.copyfile(path, os.path.join(work_dir, subdir, name))
    return f"{subdir}/{name}"
