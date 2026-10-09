#!/usr/bin/env bash
# Dock ZINC22 ligands from the command line: find them, (optionally) download them, dock them.
# Run from the repository's root, after examples/blastermaster/cli.sh (for the dock files in bm/):
#   bash examples/pydock/cli.sh
set -euo pipefail

# 1. Query: the bundles of a chemical space, with how many molecules and bytes it is (nothing is
#    downloaded). Here: 17 heavy atoms, logP 2.0-2.1, charge -2, layer x. `pydock zinc --help`
#    explains ZINC22's tranches, charges and layers (--in-stock: layers a and g).
pydock zinc query --hac 17 --logp 2 2 --charge -2 --layer x -o bundles.txt

# 2. (optional) Download the bundles, to dock them more than once.
pydock zinc download bundles.txt -o bundles/

# 3. Dock: the downloaded bundles, with pyDOCK (numba, the default) ...
pydock dock bm/dockfiles bundles/ -o screen_numba -j 4

#    ... or the list itself (each bundle downloaded, docked, deleted), with the Fortran DOCK,
#    also writing DOCK's own OUTDOCK (screen_fortran/OUTDOCK).
pydock dock bm/dockfiles bundles.txt -o screen_fortran -j 4 --engine fortran --outdock

# Results: scores.csv.gz (a row per pose) and poses.mol2.gz; rerun a stopped screen to finish it.
zcat screen_numba/scores.csv.gz | head -5

# Ligands can also be db2 / db2.gz files, directories of them, URLs, and the download lists of
# cartblanche, ZINC20 and ZINC15. A classic DOCK runs with --dock-exec /path/to/dock64.
