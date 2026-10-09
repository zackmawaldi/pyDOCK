"""DockOpt: find the dock files and INDOCK parameters that best separate known actives from
decoys, by docking both with many variations of blastermaster's parameters.

    from pydock.prep.protein import dockopt           # or: import pydock; pydock.dockopt
    dockopt.new("dockopt_job", receptor="rec.pdb", ligand="xtal-lig.pdb",
                actives="actives.tgz", decoys="decoys.tgz")
    dockopt.run("dockopt_job")                            # here, one docking run at a time
    dockopt.run("dockopt_job", scheduler="slurm")         # or on a cluster

Needs the `dockopt` extra: pip install "ucsf-dock[dockopt]".
"""
import os


def new(job_dir="dockopt_job", receptor=None, ligand=None, actives=None, decoys=None, *,
        clean=True, keep_het=()):
    """Set up a job directory; returns its path. `actives` and `decoys` are tarballs of db2
    files (default: actives.tgz and decoys.tgz in the current directory); for the rest, see
    pydock.prep.protein.blastermaster.new."""
    from .dockopt import Dockopt
    return Dockopt().new(job_dir, receptor=receptor, ligand=ligand, actives=actives, decoys=decoys,
                         clean=clean, keep_het=keep_het)


def run(job_dir=".", *, scheduler="local", n_jobs=1, dock_exec=None, temp_dir=None, config=None, **options):
    """Run a job; returns its path (results in results.csv and report.html).

    `scheduler` "local" runs here, `n_jobs` at a time (making dock files, and docking); "slurm"
    or "sge" submit to a cluster. `dock_exec` is the DOCK to run (default: the one this package ships; a classic
    dock64 works too). `config` is a YAML file to use instead of the job's dockopt_config.yaml,
    or a nested dict of values to change in it. `options`: see Dockopt.run.
    """
    from .dockopt import Dockopt
    from pydock.prep.protein.common.config import update_config_file

    config_file_path = None
    if isinstance(config, dict):
        update_config_file(os.path.join(job_dir, Dockopt.CONFIG_FILE_NAME), config)
    elif config is not None:
        config_file_path = str(config)
    return Dockopt().run(job_dir, scheduler=scheduler, n_jobs=n_jobs, dock_exec=dock_exec,
                         temp_dir=temp_dir, config_file_path=config_file_path, **options)
