"""Docking, with pyDOCK (DOCK 3.8 in Python and numba) or the Fortran DOCK.

pyDOCK's functions are these:

    from pydock.dock import load_dockfiles, read_indock, read_db2, dock_ligand
    dockfiles = load_dockfiles("bm/dockfiles")
    params = read_indock("bm/dockfiles/INDOCK")
    for lig in read_db2("lig.db2.gz"):
        result = dock_ligand(lig, dockfiles, params)       # a DockResult: poses, coordinates, ...
        print(result.status, result.poses[0].total if result.poses else None)

The Fortran DOCK (the one this package ships, or e.g. a dock64) docks files in one run:

    from pydock.dock import wrapper
    rows, mol2 = wrapper.dock("bm/dockfiles", ["a.db2.gz", "b.db2.gz"])    # OUTDOCK, poses

Both give DOCK's output (OUTDOCK rows: `result.outdock_rows()`; mol2 text), which
pydock.util.writer.ResultWriter saves. For a whole screen (files, bundles, URLs, lists of them;
in parallel, resumable), as `pydock dock` runs:

    import pydock
    pydock.dock.run("bm/dockfiles", ["ligands/", "bundles.txt"], out_dir="screen")
"""
from . import outdock, wrapper
from .pyDOCK import *  # noqa: F403 (pyDOCK's API)
from .pyDOCK import __all__ as _pydock_all


def score_mol2(dockfiles, mol2, db2=None, **options):
    """DOCK's score of the poses in `mol2`, exactly as they are placed (no docking).

    See pydock.dock.pose.score_mol2 for the options.
    """
    from .pose import score_mol2 as score

    return score(dockfiles, mol2, db2, **options)


def run(dockfiles, ligands, out_dir="docking_results", **options):
    """Dock `ligands` into `dockfiles` (a directory with an INDOCK); returns `out_dir`.

    Writes scores.csv.gz and poses.mol2.gz, and can be rerun to resume. See
    pydock.dock.screen.run for the options.
    """
    from .screen import run as run_screen
    return run_screen(dockfiles, ligands, out_dir, **options)


__all__ = [*_pydock_all, "outdock", "run", "score_mol2", "wrapper"]
