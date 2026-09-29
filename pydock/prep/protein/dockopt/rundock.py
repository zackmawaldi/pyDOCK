"""Run one docking task of a dockopt job on this machine: the Python version of rundock.bash
(which Slurm and SGE run on a cluster), used by the local job scheduler.

A task is one line of the job's docking configurations file:
    <task id> <INDOCK path> <dock file paths ...> <dock executable path>
DOCK runs in a temporary directory laid out as the INDOCK expects (`../dockfiles/<name>`);
its OUTDOCK and poses are then copied to <EXPORT_DEST>/<task id>/, OUTDOCK.0 last since that
file marks the task as done.
"""
import logging
import os
import shutil
import subprocess
import tempfile

logger = logging.getLogger(__name__)

PATH_KEYWORDS_LEFT_AS_IS = ("ligand_atom_file", "output_file_prefix")


def run_docking_task(task_id: str, env: dict) -> None:
    """Dock the molecules of env["INPUT_DIR"] with the configuration of task `task_id`.

    `env` holds the job's settings (the environment variables rundock.bash reads):
    EXPORT_DEST, TMPDIR, ARRAY_JOB_DOCKING_CONFIGURATIONS, INPUT_DIR and EXPORT_MOL2.
    A failure is logged, not raised: dockopt finds the missing OUTDOCK.0 and handles it.
    """
    try:
        _run(task_id, env)
    except Exception as e:
        logger.error(f"Docking task {task_id} failed: {e}")


def _run(task_id: str, env: dict) -> None:
    with open(env["ARRAY_JOB_DOCKING_CONFIGURATIONS"]) as f:
        fields = next(line.split() for line in f if line.split()[:1] == [task_id])
    indock_path, dock_file_paths, dock_exec = fields[1], fields[2:-1], fields[-1]
    output_dir = os.path.join(env["EXPORT_DEST"], task_id)
    os.makedirs(output_dir, exist_ok=True)

    with tempfile.TemporaryDirectory(dir=env.get("TMPDIR")) as job_dir:
        dockfiles_dir = os.path.join(job_dir, "dockfiles")
        working_dir = os.path.join(job_dir, "working")
        os.makedirs(dockfiles_dir)
        os.makedirs(working_dir)
        for path in dock_file_paths:
            os.symlink(os.path.abspath(path), os.path.join(dockfiles_dir, os.path.basename(path)))
        with open(indock_path) as f:
            indock = f.read()
        with open(os.path.join(dockfiles_dir, "INDOCK"), "w") as f:
            f.write(fix_indock_paths(indock))

        # (short relative paths: DOCK reads at most 255 characters of each)
        os.symlink(os.path.abspath(env["INPUT_DIR"]), os.path.join(working_dir, "ligands"))
        db2_paths = sorted(
            os.path.relpath(os.path.join(root, name), env["INPUT_DIR"])
            for root, _, names in os.walk(env["INPUT_DIR"]) for name in names if ".db2" in name
        )
        with open(os.path.join(working_dir, "split_database_index"), "w") as f:
            f.writelines(f"ligands/{path}\n" for path in db2_paths)

        # (a relative INDOCK path: DOCK reads at most 80 characters of it)
        with open(os.path.join(output_dir, "0.out"), "w") as out, open(os.path.join(output_dir, "0.err"), "w") as err:
            subprocess.run([dock_exec, "../dockfiles/INDOCK"], cwd=working_dir, stdout=out, stderr=err)

        mol2_path = os.path.join(working_dir, "test.mol2.gz")
        if env.get("EXPORT_MOL2", "true") == "true" and os.path.isfile(mol2_path):
            shutil.copyfile(mol2_path, os.path.join(output_dir, "test.mol2.gz.0"))
        shutil.copyfile(os.path.join(working_dir, "OUTDOCK"), os.path.join(output_dir, "OUTDOCK.0"))


def fix_indock_paths(indock: str) -> str:
    """Point the INDOCK's file paths into ../dockfiles/, as rundock.bash's fix_indock does: a path
    with a `dockfiles...` directory in it keeps only what follows that directory."""
    lines = []
    for line in indock.splitlines():
        tokens = line.split()
        if len(tokens) >= 2 and tokens[0].endswith("_file") and tokens[0] not in PATH_KEYWORDS_LEFT_AS_IS:
            parts = tokens[1].replace("\\", "/").split("/")
            dockfiles_parts = [i for i, part in enumerate(parts[:-1]) if part.startswith("dockfiles")]
            if dockfiles_parts:
                rest = "/".join(parts[dockfiles_parts[-1] + 1:])
                line = f"{tokens[0]:<30}../dockfiles/{rest}"
        lines.append(line)
    return "\n".join(lines) + "\n"
