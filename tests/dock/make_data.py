"""Make the docking test data in data/: DOCK's output for the molecules in data/ligands (public
ZINC22 molecules), docked into the test receptor's dock files (blastermaster's controls).

Usage: python make_data.py /path/to/dock64

reference_totals.csv, OUTDOCK.f90 and test.mol2.gz.f90 are made with the F90 DOCK this package
builds; OUTDOCK.dock64 and OUTDOCK.dock64_no_match (matching spheres spread apart, so nothing
matches) with a classic dock64, which is not distributed. The OUTDOCKs keep 3 poses a molecule;
the tests dock 1 (the INDOCK's number_save), and reference_totals.csv has the best.
"""
import argparse
import csv
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import pydock
from pydock.dock import outdock
from pydock.dock.pyDOCK.grids import find_dockfiles
from pydock.dock.wrapper import find_dock_exec, make_indock

DATA = Path(__file__).resolve().parent / "data"
CONTROLS = Path(__file__).resolve().parents[1] / "blastermaster" / "controls" / "rebuilt" / "default"
VDW_PARAMETERS = Path(pydock.__file__).parent / "prep" / "protein" / "blastermaster" / "defaults" / "vdw.parms.amb.mindock"
LIGANDS_DIR = "zinc22_H16P100-N-aaaaaa_public_test_molecules"  # (long, as dock64 wraps long names)


def make_dockfiles(directory) -> Path:
    """The test receptor's dock files in `directory`, with an INDOCK without minimization
    (which is random)."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    for name in ("trim.electrostatics.phi", "phi.size", "vdw.vdw", "vdw.bmp", "ligand.desolv.heavy",
                 "ligand.desolv.hydrogen", "matching_spheres.sph"):
        shutil.copy(CONTROLS / name, directory)
    shutil.copy(VDW_PARAMETERS, directory)
    indock = (CONTROLS / "INDOCK").read_text()
    (directory / "INDOCK").write_text(re.sub(r"(?m)^minimize\s+\S+", f"{'minimize':<30}no", indock))
    return directory


def run(dock_exec, work, ligands, spread_spheres=False) -> str:
    """Dock `ligands` in `work` (3 poses each), with paths as they will read in the OUTDOCK;
    returns it."""
    dockfiles = make_dockfiles(work / "dockfiles")
    if spread_spheres:  # (4x as far apart: no molecule matches)
        spheres = dockfiles / "matching_spheres.sph"
        lines = spheres.read_text().splitlines(keepends=True)
        atoms = [i for i, line in enumerate(lines) if re.match(r"^ *\d+ +-?\d+\.\d{5}", line)]
        centre = [sum(float(lines[i][5 + 10 * k:15 + 10 * k]) for i in atoms) / len(atoms) for k in range(3)]
        for i in atoms:
            xyz = [centre[k] + 4 * (float(lines[i][5 + 10 * k:15 + 10 * k]) - centre[k]) for k in range(3)]
            lines[i] = lines[i][:5] + "".join(f"{v:10.5f}" for v in xyz) + lines[i][35:]
        spheres.write_text("".join(lines))
    (work / LIGANDS_DIR).mkdir()
    for path in ligands:
        shutil.copy(path, work / LIGANDS_DIR)
    (work / "split_database_index").write_text("".join(f"{LIGANDS_DIR}/{path.name}\n" for path in ligands))
    files = {key: f"dockfiles/{path.name}" for key, path in find_dockfiles(dockfiles).items()}
    indock = re.sub(r"(?m)^(number_save|number_write)\s+\S+", lambda m: f"{m[1]:<30}3", (dockfiles / "INDOCK").read_text())
    (work / "INDOCK").write_text(make_indock(indock, files))
    subprocess.run([str(dock_exec), "INDOCK"], cwd=work, check=True, capture_output=True)
    text = (work / "OUTDOCK").read_text(errors="ignore")
    assert outdock.is_complete(text) and not outdock.errors(text), text[-2000:]
    return text


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("dock64", type=Path, help="a classic dock64")
    args = parser.parse_args()
    ligands = sorted((DATA / "ligands").glob("*.db2.gz"))
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        text = run(find_dock_exec(), tmp / "f90", ligands)
        (DATA / "OUTDOCK.f90").write_text(text)
        shutil.copy(tmp / "f90" / "test.mol2.gz", DATA / "test.mol2.gz.f90")
        with open(DATA / "reference_totals.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["source", "name", "rank", "total"])
            writer.writerows([Path(row["source"]).name, row["name"], row["rank"], f"{row['total']:.2f}"]
                             for row in outdock.read_outdock(text) if row["status"] == "ok" and row["rank"] == 1)
        (DATA / "OUTDOCK.dock64").write_text(run(args.dock64, tmp / "dock64", ligands))
        (DATA / "OUTDOCK.dock64_no_match").write_text(run(args.dock64, tmp / "no_match", ligands[:3], True))
    print(f"made {DATA}")


if __name__ == "__main__":
    main()
