"""blastermaster: DOCK's dock files (grids, matching spheres, INDOCK) from a receptor and a ligand.

    from pydock.prep.protein import blastermaster     # or: import pydock; pydock.blastermaster
    dockfiles = blastermaster.run("bm_job", receptor="rec.pdb", ligand="xtal-lig.pdb")

or in two steps, to edit the job's blastermaster_config.yaml in between:

    blastermaster.new("bm_job", receptor="rec.pdb", ligand="xtal-lig.pdb")
    dockfiles = blastermaster.run("bm_job")
"""
import os


def new(job_dir="blastermaster_job", receptor=None, ligand=None, *, clean=True, keep_het=(), overwrite=False):
    """Set up a job directory; returns its path.

    `receptor` and `ligand` are PDB files (default: rec.pdb and xtal-lig.pdb in the current
    directory). With `clean`, they are cleaned first: see pydock.prep.protein.clean, where
    `keep_het` lists the hetero groups (e.g. "ZN") to keep in the receptor.
    """
    from .blastermaster import Blastermaster
    return Blastermaster().new(job_dir, receptor=receptor, ligand=ligand, clean=clean,
                               keep_het=keep_het, overwrite=overwrite)


def run(job_dir=".", receptor=None, ligand=None, *, config=None, clean=True, keep_het=()):
    """Make the dock files of a job; returns the path of its dockfiles/ directory.

    If `job_dir` is not a job yet, it is set up first (see `new`). `config` is a YAML file to
    use instead of the job's blastermaster_config.yaml, or a nested dict of values to change
    in it, e.g. {"dock_files_generation": {"thin_spheres_elec": {"use": False}}}.
    """
    from .blastermaster import Blastermaster
    from pydock.prep.protein.common.config import update_config_file

    config_file_path = os.path.join(job_dir, Blastermaster.CONFIG_FILE_NAME)
    if not os.path.isfile(config_file_path):
        if not (receptor or os.path.isfile("rec.pdb")) or not (ligand or os.path.isfile("xtal-lig.pdb")):
            raise FileNotFoundError(f"`{job_dir}` is not a blastermaster job: to set one up, give a receptor "
                                    "and a ligand (--rec, --lig)")
        new(job_dir, receptor, ligand, clean=clean, keep_het=keep_het)
    elif receptor or ligand:
        raise ValueError(f"`{job_dir}` is already a job (its structures are in working/): use a new job directory.")
    if isinstance(config, dict):
        update_config_file(config_file_path, config)
    elif config is not None:
        config_file_path = str(config)
    return Blastermaster().run(job_dir, config_file_path=config_file_path)
