"""Optimize dock files with DockOpt, from Python (needs: pip install "ucsf-dock[dockopt]").
DockOpt docks known actives and decoys (tarballs of their db2 files) with many variations of
blastermaster's settings, and keeps those that best tell them apart.
Run from the repository's root, with your actives.tgz and decoys.tgz:
    python examples/dockopt/script.py
"""
import pandas as pd

import pydock



def main():
    job = pydock.dockopt.new("dopt", receptor="tests/rec.pdb", ligand="tests/xtal-lig.pdb",
                             actives="actives.tgz", decoys="decoys.tgz")

    # Run here, 8 at a time (making dock files, and docking), with the default two-stage config.
    # config= takes another config file (e.g. "examples/dockopt/hpc.yaml"), or a dict of changes.
    pydock.dockopt.run(job, n_jobs=8)

    # Every configuration, best first; the best dock files are in dopt/best_retrodock_jobs/*/dockfiles.
    results = pd.read_csv(f"{job}/results.csv")
    print(results[["configuration_num", "normalized_log_auc"]].head())


if __name__ == "__main__":  # (needed: n_jobs > 1 starts processes, which import this script again)
    main()
