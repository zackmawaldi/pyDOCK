"""Build ligands' db2 files from SMILES with MolSanitizer, from Python, and dock them.
Needs the ligand extra (pip install "ucsf-dock[ligand]"). Run from the repository's root, after
examples/blastermaster/script.py (for the dock files in bm/):  python examples/ligand/script.py
"""
import pydock

if __name__ == "__main__":  # (docking runs in other processes, which import this script again)
    # One molecule: its protomers and tautomers at pH 7.4, and stereoisomers of unspecified
    # stereocenters, each with its conformers and AMSOL charges and desolvation, in one db2 file.
    apap = pydock.ligand.build("CC(=O)Nc1ccc(O)cc1", "apap.db2")

    # Several (named ligands_1, ligands_2, ...), with some settings changed: `config` takes
    # MolSanitizer's option names (see pydock.ligand.DEFAULT_CONFIG for the defaults), or a YAML
    # file of them. pH=... protonates at another pH; as_is=True builds the SMILES as given.
    ligands = pydock.ligand.build(["OC(=O)c1ccccc1", "CC(C)Cc1ccc(cc1)C(C)C(=O)O"], "ligands.db2.gz",
                                  config={"numconfs": 200}, n_jobs=4)

    pydock.dock.run("bm/dockfiles", [apap, ligands], out_dir="built_ligands")
