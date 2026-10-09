"""Make dock files with blastermaster, from Python.
Run from the repository's root:  python examples/blastermaster/script.py
"""
import pydock

# Set up the job directory "bm" from a receptor and its crystal ligand, and run it: returns the
# directory of its dock files (grids, matching spheres, INDOCK, rec.pdb, rec.crg.pdb, xtal-lig.pdb,
# and settings.yaml).
dockfiles = pydock.blastermaster.run("bm", receptor="tests/rec.pdb", ligand="tests/xtal-lig.pdb")
print("dock files:", dockfiles)

# A variant: `config` changes settings of the job's blastermaster_config.yaml (here, no thin
# spheres). keep_het keeps hetero groups in the receptor, e.g. keep_het=["ZN"].
no_thin_spheres = {"dock_files_generation": {"thin_spheres_elec": {"use": False},
                                             "thin_spheres_desolv": {"use": False}}}
dockfiles = pydock.blastermaster.run("bm_no_thin_spheres", receptor="tests/rec.pdb",
                                     ligand="tests/xtal-lig.pdb", config=no_thin_spheres)
print("dock files:", dockfiles)
