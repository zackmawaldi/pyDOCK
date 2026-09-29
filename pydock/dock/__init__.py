"""Docking: dock ligands into a receptor's dock files, and save the scores and poses.

    import pydock
    pydock.dock.run("bm_job/dockfiles", ["ligands/", "bundles.txt"], out_dir="screen")

Ligands can be db2 / db2.gz files, directories of them, .db2.tgz bundles, URLs (s3:// or
https://), or files listing any of these (e.g. from `pydock zinc query`, or the download lists
of cartblanche, ZINC20 and ZINC15). Two engines dock: "numba" (pyDOCK, the default) and
"fortran" (the DOCK executable this package ships, or another one such as dock64).

For one molecule at a time, in your own loop:

    engine = pydock.dock.get_engine("numba", "bm_job/dockfiles")
    for result in engine.dock(["lig.db2.gz"]):   # a LigandResult per molecule
        print(result.name, result.status, result.poses[:1])
"""
from .engine import LigandResult, get_engine


def run(dockfiles, ligands, out_dir="docking_results", **options):
    """Dock `ligands` into `dockfiles` (a directory with an INDOCK); returns `out_dir`.

    Writes scores.csv.gz and poses.mol2.gz, and can be rerun to resume. See
    pydock.dock.screen.run for the options.
    """
    from .screen import run as run_screen
    return run_screen(dockfiles, ligands, out_dir, **options)


__all__ = ["LigandResult", "get_engine", "run"]
