#!/usr/bin/env bash
# Build ligands' db2 files from SMILES with MolSanitizer, from the command line, and dock them.
# Needs the ligand extra (pip install "ucsf-dock[ligand]"). Run from the repository's root, after
# examples/blastermaster/cli.sh (for the dock files in bm/):  bash examples/ligand/cli.sh
set -euo pipefail

# One molecule: its protomers and tautomers at pH 7.4, and stereoisomers of unspecified
# stereocenters, each with its conformers and AMSOL charges and desolvation, in one db2 file.
pydock ligand build 'CC(=O)Nc1ccc(O)cc1' -o apap.db2

# Several, from a .smi file (a SMILES and a name per line), on 4 processes, gzipped. --pH 7.0
# protonates at another pH; --as-is builds the SMILES as given; -o x.sdf / x.mol2 for other formats.
printf 'OC(=O)c1ccccc1 benzoic_acid\nCC(C)Cc1ccc(cc1)C(C)C(=O)O ibuprofen\n' > ligands.smi
pydock ligand build ligands.smi -o ligands.db2.gz -j 4

# The settings follow the lab's building pipeline: pydock/prep/ligand/default_ligand_config.yaml.
# To change some, a YAML file with only those (MolSanitizer's option names):
printf 'numconfs: 200\nenergywindow: 25\n' > fewer_confs.yaml
pydock ligand build ligands.smi -o ligands_200.db2.gz --config fewer_confs.yaml

pydock dock bm/dockfiles apap.db2 ligands.db2.gz -o built_ligands
zcat built_ligands/scores.csv.gz | head -5
