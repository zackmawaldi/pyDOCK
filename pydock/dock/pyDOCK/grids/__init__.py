"""Bundle of dockfile grids needed for pose scoring."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .phi import PhiGrid, read_phi
from .solv import SolvGrid, read_solv
from .spheres import MatchingSpheres, read_matching_spheres
from .vdw import VdwGrid, VdwParams, read_vdw, read_vdw_params


@dataclass(frozen=True)
class Dockfiles:
    """The receptor-side dockfiles one docking run needs: the phi / vdW (+ params)
    / solv scoring grids, plus the matching spheres.

    ``matching_spheres`` is what the orientation search matches against; it is
    filled in by :func:`load_dockfiles` and stays ``None`` when a
    :class:`Dockfiles` is assembled from grids alone (scoring needs no spheres).
    """
    phi: PhiGrid
    vdw: VdwGrid
    vdw_params: VdwParams
    solv: SolvGrid
    matching_spheres: MatchingSpheres | None = None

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
            f"  matching_spheres: {spheres}"
        )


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
    phi: str = "trim.electrostatics.phi*",
    phi_size: str = "phi.size*",
    vdw_bmp: str = "vdw.bmp*",
    vdw_vdw: str = "vdw.vdw*",
    vdw_params: str = "vdw.parms.amb.mindock*",
    solv_heavy: str = "ligand.desolv.heavy*",
    solv_hydrogen: str = "ligand.desolv.hydrogen*",
    matching_spheres: str = "matching_spheres.sph*",
    cluster_idx: int = 1,
    verbose: bool = True,
) -> Dockfiles:
    """Load receptor dockfile from ``dockfiles_dir`` into a :class:`Dockfiles`.

    The defaults are globs of DOCK's canonical names ending in ``*``, so both
    the plain name (``vdw.bmp``) and a run-suffixed copy (``vdw.bmp_1``) resolve, 
    choosing the first match. Pass a name without a wildcard to load an exact file.
    
    ``solv_hydrogen`` optional hydrogen solvation grid (see :func:`~pyDOCK.grids.read_solv`).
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

    dockfiles = Dockfiles(
        phi=read_phi(phi_path, phi_size_path),
        vdw=read_vdw(vdw_bmp_path, vdw_vdw_path),
        vdw_params=read_vdw_params(vdw_params_path),
        solv=read_solv(solv_heavy_path, solv_hydrogen_path),
        matching_spheres=read_matching_spheres(spheres_path, cluster_idx=cluster_idx),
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
        ):
            print(f"  {label:16s}: {path.name if path is not None else '(absent)'}")
        print(f"  {'phi grid_size':16s}: {dockfiles.phi.grid_size} "
              f"(nsize {dockfiles.phi.grid_size_source})")

    return dockfiles


__all__ = [
    "Dockfiles",
    "PhiGrid",
    "VdwGrid",
    "VdwParams",
    "SolvGrid",
    "MatchingSpheres",
    "load_dockfiles",
    "read_phi",
    "read_vdw",
    "read_vdw_params",
    "read_solv",
    "read_matching_spheres",
]
