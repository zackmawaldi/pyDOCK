"""The docking engines behind one interface: `engine.dock(db2_paths)` yields a LigandResult per
molecule. "numba" is pyDOCK (DOCK 3.8 in Python, in-process); "fortran" runs a DOCK executable
(see pydock.dock.wrapper).
"""
from __future__ import annotations

import logging
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Iterable, Iterator, Protocol, Sequence

logger = logging.getLogger(__name__)

# what is kept of each pose (the columns of scores.csv.gz)
POSE_FIELDS = ("rank", "total", "electrostatic", "van_der_waals", "polar_desolv", "apolar_desolv",
               "total_strain", "max_strain", "setnum", "matchnum")

# INDOCK keyword of each dock file -> DOCK's name for that file (a glob: jobs may add suffixes)
DOCKFILE_KEYWORDS = {
    "receptor_sphere_file": "matching_spheres.sph*",
    "vdw_parameter_file": "vdw.parms.amb.mindock*",
    "delphi_file": "trim.electrostatics.phi*",
    "chemgrid_file": "vdw.vdw*",
    "bumpmap_file": "vdw.bmp*",
    "solvmap_file": "ligand.desolv.heavy*",
    "hydrogen_solvmap_file": "ligand.desolv.hydrogen*",
}
OPTIONAL_DOCKFILES = {"hydrogen_solvmap_file"}


@dataclass
class LigandResult:
    """One molecule (db2 entry) docked.

    `status` is "ok" or why there is no pose (e.g. "no_match", "bump"); `poses` are the saved
    poses best first (dicts of POSE_FIELDS); `mol2` holds the poses written out, in DOCK's
    mol2 format; `source` is the db2 file the molecule came from.
    """
    name: str
    status: str
    poses: list = field(default_factory=list)
    mol2: str = ""
    source: str = ""
    matched: int | None = None
    numscored: int | None = None
    seconds: float | None = None


class Engine(Protocol):
    name: str

    def dock(self, db2_paths: Sequence[Path]) -> Iterable[LigandResult]:
        """Dock every molecule in these db2 (or db2.gz) files."""


def get_engine(name: str = "numba", dockfiles=".", *, indock=None, dock_exec=None) -> Engine:
    """The engine `name` ("numba" or "fortran"), set up with the dock files of `dockfiles` and
    its INDOCK (or `indock`). Giving `dock_exec` (a DOCK executable) means "fortran"."""
    if dock_exec is not None or name == "fortran":
        from .wrapper import FortranEngine
        return FortranEngine(dockfiles, indock=indock, dock_exec=dock_exec)
    if name == "numba":
        return NumbaEngine(dockfiles, indock=indock)
    raise ValueError(f"unknown engine {name!r}: use 'numba' or 'fortran'")


def find_indock(dockfiles, indock=None) -> Path:
    indock = Path(indock) if indock is not None else Path(dockfiles) / "INDOCK"
    if not indock.is_file():
        raise FileNotFoundError(f"INDOCK not found: {indock}")
    return indock


def indock_values(text: str) -> dict:
    """INDOCK keyword -> its first value (comments skipped)."""
    values = {}
    for line in text.splitlines():
        tokens = line.split("#", 1)[0].split()
        if len(tokens) >= 2:
            values.setdefault(tokens[0], tokens[1])
    return values


def resolve_dockfiles(dockfiles, indock) -> dict:
    """INDOCK keyword -> absolute path of each dock file.

    Each is looked for as the INDOCK names it (relative to the INDOCK's directory), then by that
    file name in `dockfiles`, then by DOCK's name for it in `dockfiles`; so an INDOCK written
    for another directory layout still works.
    """
    dockfiles, indock = Path(dockfiles), Path(indock)
    values = indock_values(indock.read_text())
    files = {}
    for keyword, pattern in DOCKFILE_KEYWORDS.items():
        candidates = []
        if keyword in values:
            path = Path(values[keyword])
            candidates += [path if path.is_absolute() else indock.parent / path, dockfiles / path.name]
        candidates += sorted(dockfiles.glob(pattern))
        found = next((c for c in candidates if c.is_file()), None)
        if found is not None:
            files[keyword] = found.resolve()
        elif keyword not in OPTIONAL_DOCKFILES:
            raise FileNotFoundError(f"no {keyword} ({pattern}) in {dockfiles}")
    return files


class NumbaEngine:
    """pyDOCK: DOCK 3.8's search and scoring in Python, compiled with numba (the first molecule
    of a process also compiles the kernels, or loads them from numba's cache)."""
    name = "numba"

    def __init__(self, dockfiles, indock=None):
        from .pyDOCK import load_dockfiles, read_indock

        indock = find_indock(dockfiles, indock)
        files = resolve_dockfiles(dockfiles, indock)
        self.params = read_indock(indock, verbose=False)
        self.dockfiles = load_dockfiles(
            Path(dockfiles), verbose=False,
            phi=str(files["delphi_file"]), vdw_bmp=str(files["bumpmap_file"]),
            vdw_vdw=str(files["chemgrid_file"]), vdw_params=str(files["vdw_parameter_file"]),
            solv_heavy=str(files["solvmap_file"]),
            solv_hydrogen=str(files.get("hydrogen_solvmap_file", "ligand.desolv.hydrogen*")),
            matching_spheres=str(files["receptor_sphere_file"]),
        )

    def dock(self, db2_paths: Sequence[Path]) -> Iterator[LigandResult]:
        from .pyDOCK import dock_ligand, format_poses_mol2, read_db2

        number = 0  # (the molecule's number in DOCK's output)
        for path in db2_paths:
            try:
                ligands = read_db2(Path(path))
            except Exception as e:
                yield LigandResult(Path(path).name, f"read_error: {type(e).__name__}: {e}", source=str(path))
                continue
            for lig in ligands:
                number += 1
                try:
                    result = dock_ligand(lig, self.dockfiles, self.params)
                except Exception as e:
                    logger.debug(f"{lig.name} failed", exc_info=True)
                    yield LigandResult(lig.name, f"error: {type(e).__name__}: {e}", source=str(path))
                    continue
                written = replace(result, poses=result.poses[: self.params.number_write])
                yield LigandResult(
                    name=result.name,
                    status=result.status,
                    poses=[{name: getattr(pose, name) for name in POSE_FIELDS} for pose in result.poses],
                    mol2=format_poses_mol2(written, lig, number=number, ligand_source_file=str(path),
                                           score_max=self.params.mol2_score_max),
                    source=str(path),
                    matched=result.matched,
                    numscored=result.numscored,
                    seconds=result.dock_seconds,
                )
