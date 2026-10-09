"""Dock from Python: one ligand at a time with pyDOCK, files with the Fortran DOCK, saving
results, and whole screens.
Run from the repository's root, after examples/blastermaster/script.py (for the dock files in bm/):
    python examples/pydock/script.py
"""
import glob

import pydock
from pydock.dock import dock_ligand, format_poses_mol2, load_dockfiles, read_db2, read_indock, wrapper
from pydock.util.writer import ResultWriter


def main():
    ligands = sorted(glob.glob("tests/dock/data/ligands/*.db2.gz"))

    # pyDOCK (DOCK 3.8 in Python and numba): load the dock files once, then dock molecule by molecule.
    dockfiles = load_dockfiles("bm/dockfiles", verbose=False)  # (verbose=True prints what was read)
    params = read_indock("bm/dockfiles/INDOCK", verbose=False)
    for lig in read_db2(ligands[0]):
        result = dock_ligand(lig, dockfiles, params)  # a DockResult: status, poses best first, ...
        best = result.poses[0] if result.poses else None
        print(result.name, result.status, best.total if best else "", best.xyz.shape if best else "")

    # The Fortran DOCK docks files in one run, returning its OUTDOCK (a dict per pose) and poses.
    # (dock_exec="/path/to/dock64" runs a classic DOCK; work_dir keeps DOCK's own files.)
    rows, mol2 = wrapper.dock("bm/dockfiles", ligands, work_dir="fortran_run")
    print(len(rows), "poses from the Fortran DOCK, best:", min(row["total"] for row in rows if row["total"] is not None))

    # Save results as `pydock dock` does: scores.csv.gz, poses.mol2.gz (and OUTDOCK with outdock=True).
    # A commit marks sources done, so a rerun of your loop can skip them (writer.done).
    with ResultWriter("my_screen", outdock=True) as writer:
        for path in ligands:
            if path in writer.done:
                continue
            for lig in read_db2(path):
                result = dock_ligand(lig, dockfiles, params)
                writer.write(result.outdock_rows(path, lig), format_poses_mol2(result, lig))
            writer.commit([path])
        writer.finish()

    # A whole screen, in parallel and resumable: files, directories, bundles, URLs or lists of them.
    pydock.dock.run("bm/dockfiles", ligands, out_dir="screen", n_jobs=4)


if __name__ == "__main__":  # (needed: pydock.dock.run's processes import this script again)
    main()
