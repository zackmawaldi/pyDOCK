"""Compare blastermaster's output on the test fixtures with the control files.

The controls were made with the programs this package builds (manylinux wheel); pydock3 checked
them against the original programs (prebuilt with PGI compilers).
"""
import pytest

from compare import Tolerance, compare_files
from harness import CONFIGS, CONTROLS_DIR, run_job, run_steps_in_isolation

# Floating-point differences between builds (file name -> tolerance; other files must match exactly)
TOLERANCES = {
    "vdw.vdw": Tolerance(rtol=1e-4, atol=1e-4),  # float32 rounding
    "trim.electrostatics.phi": Tolerance(atol=0.02),  # kT/e; values span about -1000 to 1000
    "ligand.desolv.heavy": Tolerance(atol=0.0011),  # 1 in the last printed digit
    "ligand.desolv.hydrogen": Tolerance(atol=0.0011),
}

NOT_COMPARED = {"blastermaster_config.yaml"}


def assert_matches_controls(produced, control_dir, expected_file_names):
    missing = sorted(expected_file_names - produced.keys())
    unexpected = sorted(produced.keys() - expected_file_names)
    results = [
        compare_files(control_dir / name, produced[name], name, TOLERANCES.get(name, Tolerance()))
        for name in sorted(expected_file_names & produced.keys())
    ]
    problems = [str(r) for r in results if not r.ok]
    problems += [f"{name}: not produced" for name in missing]
    problems += [f"{name}: produced but not in controls" for name in unexpected]
    assert not problems, "\n".join(problems)


def control_files(control_dir):
    return {p.name: p for p in control_dir.iterdir() if p.name not in NOT_COMPARED}


@pytest.mark.parametrize("config_name", CONFIGS)
def test_end_to_end(tmp_path, config_name):
    control_dir = CONTROLS_DIR / "rebuilt" / config_name
    produced = run_job(tmp_path, config_name)
    assert_matches_controls(produced, control_dir, set(control_files(control_dir)))
    dockfiles = {p.name for p in (tmp_path / "job" / "dockfiles").iterdir()}
    assert {"rec.pdb", "rec.crg.pdb", "xtal-lig.pdb", "settings.yaml"} <= dockfiles


@pytest.mark.parametrize("config_name", CONFIGS)
def test_steps_in_isolation(tmp_path, config_name):
    control_dir = CONTROLS_DIR / "rebuilt" / config_name
    produced = run_steps_in_isolation(tmp_path, config_name, control_dir)
    assert_matches_controls(produced, control_dir, set(control_files(control_dir)) - {"INDOCK"})
