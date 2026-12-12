"""Run a compiled DOCK 3.8 via wrapper: the F90 version this package builds from native/dock,
or a classic pre-compiled dock64.

    from pydock.dock import wrapper
    rows, mol2 = wrapper.dock("bm/dockfiles", ["a.db2.gz", "b.db2.gz"])

`rows` is DOCK's OUTDOCK (a dict per saved pose, see pydock.dock.outdock), `mol2` the poses it
wrote (test.mol2.gz). The wrapper follows DOCK classic rules, and the F90 version this
package builds reads and writes the same, so either runs the same way:
  * file paths of at most 80 characters (longer ones are linked to under a short name)
  * the dock files are found in the dock files directory by DOCK's names (as pyDOCK finds them)
  * DOCK exits with status 0 even when it stops on an error, so OUTDOCK is checked instead
The INDOCK is passed on as it is, except for the file paths and two output-only keywords the
wrapper sets itself (OUTPUT_KEYWORDS). F90-only options such as `rank_by_energy` work with the
F90 version; dock64 stops with an error on them ("keyword not recognized"), as on any keyword it
does not know, and dock() raises it.
"""
from __future__ import annotations

import gzip
import os
import shutil
import subprocess
import tempfile
from contextlib import nullcontext
from pathlib import Path

from . import outdock
from .pyDOCK.grids import find_dockfiles

MAX_PATH_LENGTH = 80  # (characters of a file path the classic DOCK reads)
# F90-only keywords about what OUTDOCK shows: left to their defaults, which the wrapper reads
OUTPUT_KEYWORDS = ("print_ligand_source_file", "print_percent_screened")


def dock(dockfiles, db2_files, *, indock=None, dock_exec=None, work_dir=None) -> tuple[list, str]:
    """Dock the molecules of `db2_files` into the dock files of the directory `dockfiles`, with
    its INDOCK (or `indock`), by running DOCK (`dock_exec`: see find_dock_exec).

    Returns (rows, mol2): OUTDOCK's rows, with each `source` the db2 file as given, and the
    text of the poses DOCK wrote. DOCK runs in a temporary directory, or in `work_dir`, which
    then keeps its files (INDOCK, split_database_index, OUTDOCK, test.mol2.gz).
    """
    dock_exec = find_dock_exec(dock_exec)
    indock_text = Path(indock or Path(dockfiles) / "INDOCK").read_text()
    # SymDOCK is pyDOCK-only: the DOCK this package builds is stock DOCK 3.8 and would
    # stop on `sym_affine_file` ("keyword not recognized"), silently losing the
    # ligand-ligand term if the keyword were dropped instead. A SymDOCK build passed as
    # dock_exec does handle it, and the operator is linked in and repathed like any
    # other dock file, so only the packaged executable is refused.
    if "sym_affine_file" in find_dockfiles(dockfiles) and dock_exec == find_dock_exec(None):
        raise ValueError(
            f"{dockfiles} holds an affine_transformation.txt (SymDOCK), which the DOCK "
            f"this package ships cannot score. Dock with the numba engine (pyDOCK "
            f"implements SymDOCK), or pass a SymDOCK executable as dock_exec / --dock-exec.")
    with nullcontext(work_dir) if work_dir else tempfile.TemporaryDirectory(prefix="pydock_dock_") as work:
        os.makedirs(work, exist_ok=True)
        files = {key: short_path(os.path.abspath(path), work, "dockfiles") for key, path in find_dockfiles(dockfiles).items()}
        names = {short_path(os.path.abspath(path), work, "ligands", f"{i:05d}"): str(path)
                 for i, path in enumerate(db2_files)}  # (the name DOCK reads -> the file as given)
        with open(os.path.join(work, "split_database_index"), "w", encoding="utf-8", newline="\n") as f:
            f.writelines(f"{name}\n" for name in names)
        with open(os.path.join(work, "INDOCK"), "w", encoding="utf-8", newline="\n") as f:
            f.write(make_indock(indock_text, files))

        proc = subprocess.run([str(dock_exec), "INDOCK"], cwd=work, capture_output=True, text=True)
        outdock_path = os.path.join(work, "OUTDOCK")
        # DOCK's files are ASCII by spec, but read them as UTF-8 (what this package writes) with a
        # placeholder for any stray byte: the locale encoding would be cp1252 on Windows, which
        # rejects bytes DOCK does write, and a pose's header comment must not sink a whole run.
        text = open(outdock_path, encoding="utf-8", errors="replace").read() if os.path.isfile(outdock_path) else ""
        if proc.returncode != 0 or not outdock.is_complete(text) or outdock.errors(text):
            problem = outdock.errors(text) or (proc.stderr or text).strip().splitlines()[-5:]
            raise RuntimeError(f"DOCK ({dock_exec}) failed: " + " | ".join(problem))
        mol2_path = os.path.join(work, "test.mol2.gz")
        mol2 = (gzip.open(mol2_path, "rt", encoding="utf-8", errors="replace").read()
                if os.path.isfile(mol2_path) else "")

    rows = outdock.read_outdock(text)
    for row in rows:
        row["source"] = names.get(row["source"], row["source"])
    return rows, mol2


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
    """The INDOCK to run with: the dock files at the paths in `files` (by INDOCK keyword),
    ligands from split_database_index, poses to test.mol2.gz. Keywords are changed or dropped,
    never added."""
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


def short_path(path, work_dir, subdir, name=None) -> str:
    """`path` if DOCK can read it all, else a link to it (or, where links are not allowed, a
    copy) in `work_dir`/`subdir`, named `name` (default: the file's name), returned as a path
    relative to `work_dir`, where DOCK runs."""
    path = str(path)
    if len(path) <= MAX_PATH_LENGTH:
        return path
    name = name + "".join(Path(path).suffixes[-2:]) if name else Path(path).name
    link = os.path.join(work_dir, subdir, name)
    os.makedirs(os.path.dirname(link), exist_ok=True)
    if os.path.lexists(link):
        os.remove(link)
    try:
        os.symlink(path, link)
    except OSError:  # (e.g. Windows without the right to make links)
        shutil.copyfile(path, link)
    return f"{subdir}/{name}"
