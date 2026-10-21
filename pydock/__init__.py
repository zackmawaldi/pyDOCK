"""pydock: UCSF DOCK 3.8 from Python.

    pydock.blastermaster  receptor preparation: dock files from a receptor and a ligand
    pydock.dockopt        optimize the dock files with known actives and decoys
    pydock.ligand         build ligands' db2 files from SMILES (MolSanitizer)
    pydock.zinc           find ZINC22 ligands (counts, sizes, bundle lists) and download them
    pydock.dock           dock ligands, with the numba DOCK or the Fortran DOCK

"""
import importlib

try:
    from importlib.metadata import version as _version
    __version__ = _version("ucsf-dock")
except Exception:  # (not installed)
    __version__ = "unknown"

_SUBMODULES = {
    "blastermaster": "pydock.prep.protein.blastermaster",
    "dockopt": "pydock.prep.protein.dockopt",
    "ligand": "pydock.prep.ligand",
    "zinc": "pydock.util.zinc",
    "dock": "pydock.dock",
}


def __getattr__(name):
    if name in _SUBMODULES:
        return importlib.import_module(_SUBMODULES[name])
    raise AttributeError(f"module 'pydock' has no attribute {name!r}")
