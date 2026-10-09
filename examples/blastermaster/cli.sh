#!/usr/bin/env bash
# Make dock files with blastermaster, from the command line.
# Run from the repository's root:  bash examples/blastermaster/cli.sh
set -euo pipefail

# One command: set up the job directory "bm" from a receptor and its crystal ligand, and run it.
# The PDB files are cleaned first (waters and hetero groups removed, hydrogens removed, residues
# in order, ...); --keep-het ZN MG keeps some hetero groups, --no-clean uses the files as they are.
pydock blastermaster run bm --rec tests/rec.pdb --lig tests/xtal-lig.pdb

# The dock files: grids, matching spheres, INDOCK, the receptor and ligand (rec.pdb, rec.crg.pdb,
# xtal-lig.pdb), and settings.yaml (the settings used).
ls bm/dockfiles

# Or in two steps, to change the settings in between:
#   pydock blastermaster new bm2 --rec tests/rec.pdb --lig tests/xtal-lig.pdb
#   (edit bm2/blastermaster_config.yaml)
#   pydock blastermaster run bm2
