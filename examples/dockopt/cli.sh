#!/usr/bin/env bash
# Optimize dock files with DockOpt, from the command line.
# DockOpt docks known actives and decoys (tarballs of their db2 files: actives.tgz, decoys.tgz)
# with many variations of blastermaster's settings, and keeps those that best tell them apart.
# Run from the repository's root, with your actives.tgz and decoys.tgz:
#   bash examples/dockopt/cli.sh
set -euo pipefail

pydock dockopt new dopt --rec tests/rec.pdb --lig tests/xtal-lig.pdb --actives actives.tgz --decoys decoys.tgz

# Run here, 8 at a time (making dock files, and docking). The default config has two stages:
# 20 matching sphere perturbations, then the best spheres with 14 x 10 thin sphere distances.
pydock dockopt run dopt -j 8

# Results: dopt/results.csv (every configuration, best first), dopt/report.html, and the best
# configurations' dock files (with the receptor, ligand and settings.yaml) in
# dopt/best_retrodock_jobs/*/dockfiles.

# On a cluster, every combination at once (examples/dockopt/hpc.yaml: 2,800 configurations):
#   export SBATCH_EXEC=$(which sbatch) SQUEUE_EXEC=$(which squeue)
#   pydock dockopt run dopt --config examples/dockopt/hpc.yaml --scheduler slurm
