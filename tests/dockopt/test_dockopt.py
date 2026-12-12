"""DockOpt pieces that do not need a whole run (skipped without the `dockopt` extra)."""
import inspect
import shutil
import subprocess
from pathlib import Path

import pytest

pytest.importorskip("pandas")
pytest.importorskip("networkx")

from pydock.prep.protein.common.util import filter_kwargs_for_callable  # noqa: E402
from pydock.prep.protein.dockopt.files import OutdockFile  # noqa: E402
from pydock.prep.protein.dockopt.job_schedulers import SCHEDULERS, LocalJobScheduler  # noqa: E402
from pydock.prep.protein.dockopt.rundock import fix_indock_paths  # noqa: E402

DATA = Path(__file__).resolve().parents[1] / "dock" / "data"


@pytest.mark.parametrize("name", ["OUTDOCK.f90", "OUTDOCK.dock64"])
def test_outdock_dataframe(name):
    df = OutdockFile(str(DATA / name)).get_dataframe()
    assert len(df) == 36 and df["db2_file_path"].nunique() == 8
    assert df["Total"].astype(float).min() < -20 and list(df.columns[:3]) == ["db2_file_path", "mol#", "id_num"]


def test_kwargs_reach_steps_that_take_kwargs():
    """Custom desolvation radii used to be dropped: those steps take them as **kwargs."""
    from pydock.prep.protein.blastermaster.steps.ligand_desolvation import (
        HeavyAtomLigandDesolvationScoringGridGenerationStep as Step)
    assert inspect.getfullargspec(Step).varkw is not None
    assert "probe_radius_parameter" in filter_kwargs_for_callable({"probe_radius_parameter": 1.2}, Step)
    assert filter_kwargs_for_callable({"a": 1, "b": 2}, lambda a: a) == {"a": 1}


def test_matching_spheres_perturbation_step_signature():
    """The default config's perturbation step used to raise a TypeError when built."""
    from pydock.prep.protein.blastermaster.util import BlasterStep
    source = inspect.getsource(__import__(
        "pydock.prep.protein.dockopt.dock_files_modification.matching_spheres_perturbation", fromlist=["x"]))
    assert "program_file_path" not in source and "program_file_path" not in inspect.signature(BlasterStep).parameters


def test_local_scheduler():
    scheduler = SCHEDULERS["local"](n_jobs=2)
    assert isinstance(scheduler, LocalJobScheduler) and not scheduler.job_is_on_queue("x")
    ran = []

    class Step:
        def run(self):
            ran.append(True)

    assert scheduler.submit_single_step(Step()).stderr == "" and ran == [True]


def test_fix_indock_paths():
    indock = "ligand_atom_file   split_database_index\ndelphi_file   /a/b/dockfiles_3/sub/trim.phi\nchemgrid_file  vdw.vdw\n"
    assert fix_indock_paths(indock).splitlines() == [
        "ligand_atom_file   split_database_index",
        f"{'delphi_file':<30}../dockfiles/sub/trim.phi",
        "chemgrid_file  vdw.vdw",
    ]


def test_rundock_bash_syntax():
    path = Path(__file__).resolve().parents[2] / "pydock" / "prep" / "protein" / "dockopt" / "rundock.bash"
    # A bash that runs, not just one on the PATH: Windows has a bash.exe that is only a WSL
    # stub, and it exits 1 ("no installed distributions") whatever it is asked to do.
    if shutil.which("bash") is None or subprocess.run(["bash", "-c", "exit 0"], capture_output=True).returncode != 0:
        pytest.skip("no working bash")
    assert subprocess.run(["bash", "-n", str(path)]).returncode == 0
