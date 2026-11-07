"""Bundle of dockfile grids needed for pose scoring."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .phi import PhiGrid, read_phi
from .solv import SolvGrid, read_solv
from .spheres import MatchingSpheres, read_matching_spheres
from .symmetry import Symmetry, read_affine
from .vdw import VdwGrid, VdwParams, read_vdw, read_vdw_params


@dataclass(frozen=True)
class Dockfiles:
    """The receptor-side dockfiles one docking run needs: the phi / vdW (+ params)
    / solv scoring grids, plus the matching spheres.

    ``matching_spheres`` is what the orientation search matches against; it is
    filled in by :func:`load_dockfiles` and stays ``None`` when a
    :class:`Dockfiles` is assembled from grids alone (scoring needs no spheres).

    ``symmetry`` is SymDOCK's affine operator, loaded when the dock files hold an
    ``affine_transformation.txt``. When it is there, docking adds the ligand's
    interaction with its own symmetry mate to every score (see
    :mod:`~pyDOCK.grids.symmetry`); when it is ``None``, docking is plain DOCK 3.8.
    """
    phi: PhiGrid
    vdw: VdwGrid
    vdw_params: VdwParams
    solv: SolvGrid
    matching_spheres: MatchingSpheres | None = None
    symmetry: Symmetry | None = None

    def __str__(self) -> str:
        phi, vdw, solv = self.phi, self.vdw, self.solv
        n_types = int(self.vdw_params.sqrt_a.shape[0])
        spheres = ("not loaded" if self.matching_spheres is None
                   else f"{self.matching_spheres.xyz.shape[0]} spheres")
        nx, ny, nz = (int(v) for v in vdw.n_points)
        return (
            "Dockfiles:\n"
            f"  phi             : {phi.grid_size}^3 grid, {phi.pts_per_angstrom:g} pts/Å "
            f"(nsize {phi.grid_size_source})\n"
            f"  vdw             : {nx}x{ny}x{nz} grid, {vdw.spacing:g} Å/pt\n"
            f"  vdw_params      : {n_types} vdw types\n"
            f"  solv            : {solv.pts_per_angstrom} pts/Å, "
            f"hydrogen grid {'present' if solv.has_hydrogen else 'absent'}\n"
            f"  matching_spheres: {spheres}\n"
            f"  symmetry        : {self.symmetry or 'not loaded (plain DOCK 3.8)'}"
        )


# DOCK's names for the dock files, by the INDOCK keyword that names each one. Globs, so a
# run-suffixed copy (vdw.vdw_1) is found too; the hydrogen desolvation grid is optional.
DOCKFILE_NAMES = {
    "delphi_file": "trim.electrostatics.phi*",
    "chemgrid_file": "vdw.vdw*",
    "bumpmap_file": "vdw.bmp*",
    "vdw_parameter_file": "vdw.parms.amb.mindock*",
    "solvmap_file": "ligand.desolv.heavy*",
    "hydrogen_solvmap_file": "ligand.desolv.hydrogen*",
    "receptor_sphere_file": "matching_spheres.sph*",
    "sym_affine_file": "affine_transformation.txt*",  # SymDOCK; absent = plain DOCK 3.8
}
OPTIONAL_DOCKFILES = {"hydrogen_solvmap_file", "sym_affine_file"}


def find_dockfiles(dockfiles_dir: Path) -> dict[str, Path]:
    """INDOCK keyword -> path of each dock file in ``dockfiles_dir``, found by DOCK's names
    (as :func:`load_dockfiles` finds them)."""
    found = {key: _resolve(Path(dockfiles_dir), pattern, optional=key in OPTIONAL_DOCKFILES)
             for key, pattern in DOCKFILE_NAMES.items()}
    return {key: path for key, path in found.items() if path is not None}


def _resolve(dockfiles_dir: Path, pattern: str, *, optional: bool = False) -> Path | None:
    """Resolve one dockfile name against ``dockfiles_dir``.

    A ``pattern`` containing a wildcard (``* ? [``) is globbed and the first
    match (sorted, for determinism) is returned; a plain name is used verbatim.
    ``optional`` returns ``None`` instead of raising when nothing is found.
    """
    if any(c in pattern for c in "*?["):
        matches = sorted(dockfiles_dir.glob(pattern))
        if matches:
            return matches[0]
        if optional:
            return None
        raise FileNotFoundError(
            f"no dockfile matching {pattern!r} in {dockfiles_dir}")
    path = dockfiles_dir / pattern
    if optional and not path.exists():
        return None
    return path


def load_dockfiles(
    dockfiles_dir: Path,
    *,
    phi: str = DOCKFILE_NAMES["delphi_file"],
    phi_size: str = "phi.size*",
    vdw_bmp: str = DOCKFILE_NAMES["bumpmap_file"],
    vdw_vdw: str = DOCKFILE_NAMES["chemgrid_file"],
    vdw_params: str = DOCKFILE_NAMES["vdw_parameter_file"],
    solv_heavy: str = DOCKFILE_NAMES["solvmap_file"],
    solv_hydrogen: str = DOCKFILE_NAMES["hydrogen_solvmap_file"],
    matching_spheres: str = DOCKFILE_NAMES["receptor_sphere_file"],
    symmetry: str = DOCKFILE_NAMES["sym_affine_file"],
    cluster_idx: int = 1,
    verbose: bool = True,
) -> Dockfiles:
    """Load receptor dockfile from ``dockfiles_dir`` into a :class:`Dockfiles`.

    The defaults are globs of DOCK's canonical names ending in ``*``, so both
    the plain name (``vdw.bmp``) and a run-suffixed copy (``vdw.bmp_1``) resolve, 
    choosing the first match. Pass a name without a wildcard to load an exact file.
    
    ``solv_hydrogen`` optional hydrogen solvation grid (see :func:`~pyDOCK.grids.read_solv`).
    ``symmetry`` optional SymDOCK affine operator (see :func:`~pyDOCK.grids.read_affine`);
    when the file is there, docking scores the ligand against its symmetry mate too.
    ``cluster_idx`` selects the sphere cluster (see :func:`~pyDOCK.read_matching_spheres`).
    ``phi.size`` is optional: if absent, the grid size is recovered from the phi grid
    itself (see :func:`~pyDOCK.grids.read_phi`).
    ``verbose`` (the default) the resolved paths are printed to stdout.
    """
    d = Path(dockfiles_dir)
    phi_path = _resolve(d, phi)
    phi_size_path = _resolve(d, phi_size, optional=True)
    vdw_bmp_path = _resolve(d, vdw_bmp)
    vdw_vdw_path = _resolve(d, vdw_vdw)
    vdw_params_path = _resolve(d, vdw_params)
    solv_heavy_path = _resolve(d, solv_heavy)
    solv_hydrogen_path = _resolve(d, solv_hydrogen, optional=True)
    spheres_path = _resolve(d, matching_spheres)
    symmetry_path = _resolve(d, symmetry, optional=True)

    dockfiles = Dockfiles(
        phi=read_phi(phi_path, phi_size_path),
        vdw=read_vdw(vdw_bmp_path, vdw_vdw_path),
        vdw_params=read_vdw_params(vdw_params_path),
        solv=read_solv(solv_heavy_path, solv_hydrogen_path),
        matching_spheres=read_matching_spheres(spheres_path, cluster_idx=cluster_idx),
        symmetry=None if symmetry_path is None else read_affine(symmetry_path),
    )

    if verbose:
        print(f"Loaded dockfiles from {d}:")
        for label, path in (
            ("phi", phi_path), ("phi.size", phi_size_path),
            ("vdw.bmp", vdw_bmp_path), ("vdw.vdw", vdw_vdw_path),
            ("vdw_params", vdw_params_path),
            ("solv.heavy", solv_heavy_path),
            ("solv.hydrogen", solv_hydrogen_path),
            ("matching_spheres", spheres_path),
            ("symmetry", symmetry_path),
        ):
            print(f"  {label:16s}: {path.name if path is not None else '(absent)'}")
        print(f"  {'phi grid_size':16s}: {dockfiles.phi.grid_size} "
              f"(nsize {dockfiles.phi.grid_size_source})")

    return dockfiles


__all__ = [
    "DOCKFILE_NAMES",
    "Dockfiles",
    "PhiGrid",
    "VdwGrid",
    "VdwParams",
    "SolvGrid",
    "MatchingSpheres",
    "Symmetry",
    "find_dockfiles",
    "load_dockfiles",
    "read_phi",
    "read_vdw",
    "read_vdw_params",
    "read_solv",
    "read_matching_spheres",
    "read_affine",
]
