# ucsf-dock

UCSF DOCK 3.8 from Python and the command line: prepare a receptor (blastermaster, DockOpt),
find ligands in ZINC22 or build them from SMILES (MolSanitizer), and dock them with pyDOCK (DOCK 3.8 in Python/numba) or the Fortran
DOCK. One command, `pydock`, and the same functions from Python.

```
pip install ucsf-dock                # docking, blastermaster, ZINC
pip install "ucsf-dock[dockopt]"     # + DockOpt
pip install "ucsf-dock[ligand]"      # + ligand building (MolSanitizer)
```

Wheels are prebuilt for Linux (x86_64, aarch64; glibc 2.28+), macOS (arm64, x86_64) and Windows
(x86_64), with DOCK and blastermaster's programs compiled in: nothing is compiled when you
install. Python 3.11 or later.

## A docking screen, start to finish

```
pydock blastermaster run bm --rec rec.pdb --lig xtal-lig.pdb         # 1. dock files: bm/dockfiles
pydock zinc query --hac 17 25 --logp -1 3.5 --charge 0 --in-stock -o bundles.txt   # 2. ligands
pydock dock bm/dockfiles bundles.txt -o screen                       # 3. dock
```

or in Python:

```python
import pydock

if __name__ == "__main__":  # (docking runs in other processes, which import this script again)
    dockfiles = pydock.blastermaster.run("bm", receptor="rec.pdb", ligand="xtal-lig.pdb")
    q = pydock.zinc.query(hac=(17, 25), logp=(-1, 3.5), charge=0, in_stock=True)
    print(q.summary())
    pydock.dock.run(dockfiles, q.urls, out_dir="screen")
```

## Receptor preparation

**blastermaster** makes DOCK's dock files (grids, matching spheres, INDOCK) from a receptor and
its crystal ligand:

```
pydock blastermaster new bm --rec rec.pdb --lig xtal-lig.pdb   # set up; edit bm/blastermaster_config.yaml
pydock blastermaster run bm                                    # -> bm/dockfiles/
```

`run` also sets up the job if needed, so `pydock blastermaster run bm --rec rec.pdb --lig
xtal-lig.pdb` does both. `dockfiles/` also holds the receptor (`rec.pdb`, and `rec.crg.pdb`
with its hydrogens and charges), the ligand (`xtal-lig.pdb`), and `settings.yaml`, the settings
the dock files were made with. The PDB files are cleaned first (`pydock.prep.protein.clean`):
waters and hetero groups are removed (keep some with `--keep-het ZN MG`), hydrogens are removed
(reduce adds them back), ACE/NMA caps are fixed, residues are put in order and insertion codes
renumbered. `--no-clean` uses the files as they are.

**DockOpt** finds the dock files and INDOCK parameters that best separate known actives from
decoys, by docking both with variations of blastermaster's parameters:

```
pydock dockopt new job --rec rec.pdb --lig xtal-lig.pdb --actives actives.tgz --decoys decoys.tgz
pydock dockopt run job -j 4                       # on this machine, 4 at a time
pydock dockopt run job --scheduler slurm          # or on a cluster (slurm, sge)
```

The default config runs in two stages, 160 docking configurations: 20 matching sphere
perturbations, then the best spheres with 14 x 10 thin sphere distances (electrostatics and
desolvation). `examples/dockopt/hpc.yaml`, for a cluster, tries every combination at once
(2,800). `-j` makes dock files and docks that many at a time. Results: `job/results.csv`,
`job/report.html`, and the best configurations' dock files (with the receptor, the ligand and
`settings.yaml`, as blastermaster's) in `job/best_retrodock_jobs/`.

## ZINC22 ligands

`pydock zinc query` lists the bundles of a chemical space, with its size (nothing is
downloaded): the number of molecules (from cartblanche), the download size (exact, from AWS),
and the size once extracted. `pydock zinc --help` explains how ZINC22 is organized (tranches,
charges, layers).

```
pydock zinc query --hac 20 --logp 1 2 --charge -1 0 1 --layer a g -o bundles.txt
pydock zinc download bundles.txt -o bundles/      # optional: keep a copy
pydock dock bm/dockfiles bundles/ -o screen       # dock the downloaded bundles ...
pydock dock bm/dockfiles bundles.txt -o screen    # ... or download, dock and delete, a few at a time
```

Files come from AWS (`s3://zinc3d`, no account needed) or, with `--source https`, from
files.docking.org. Lists downloaded from cartblanche, ZINC20 or ZINC15 (curl, wget, PowerShell,
URI, AWS) work the same way.

## Ligand building

`pydock ligand build` builds SMILES into a db2 file with
[MolSanitizer](https://github.com/Carlssonlab/MolSanitizer) (the `ligand` extra): the protomers
and tautomers at pH 7.4 and the stereoisomers of unspecified stereocenters, each a molecule of
its own in the file, with its conformers and AMSOL charges and desolvation.

```
pydock ligand build 'CC(=O)Nc1ccc(O)cc1' -o apap.db2         # -o x.db2.gz, x.sdf, x.mol2 also
pydock ligand build ligands.smi -o ligands.db2.gz -j 4        # a SMILES and a name per line
pydock ligand build 'OC(=O)c1ccccc1' --as-is                  # as given: no protonation, tautomers
```

or in Python, `pydock.ligand.build("CC(=O)Nc1ccc(O)cc1", "apap.db2")`. The settings, in
MolSanitizer's option names, follow the lab's building pipeline (CORINA, OMEGA, cxcalc: 600
conformers, a 12 kcal/mol window, pH 7.4): `pydock/prep/ligand/default_ligand_config.yaml`.
`--config my.yaml` (or `config={...}`) changes some of them, and takes any other MolSanitizer
option. Building takes seconds per molecule: for many, ZINC22 or the lab's pipeline. Please cite
MolSanitizer: Lam, T.-P.; Pach, S.; et al. *ChemRxiv* **2026**, DOI 10.26434/chemrxiv.15010189/v1.

## Docking

```
pydock dock DOCKFILES LIGANDS... [-o DIR] [--engine numba|fortran] [--dock-exec PATH] [-j N] [--no-poses]
```

- **LIGANDS**: db2 / db2.gz files, directories of them, .db2.tgz bundles, s3:// or https://
  URLs, and files listing any of these.
- **Engines**: `numba` (pyDOCK, the default) or `fortran` (the DOCK executable this package
  ships). `--dock-exec` runs another DOCK, such as a classic dock64. Both find the dock files in
  DOCKFILES by DOCK's names, read the same INDOCK, and give the same results, to rounding.
- **Output**: `DIR/scores.csv.gz`, a row per saved pose (name, source, status, rank, total and
  its terms, ...), and `DIR/poses.mol2.gz`, in DOCK's mol2 format; with `--outdock`, also
  `DIR/OUTDOCK`, in DOCK's own format, for the tools that read it. `--no-poses` saves no
  `poses.mol2.gz`, for large screens: every molecule's scores are still kept. Results are saved
  as each source is done. A stopped screen is resumed by rerunning the same command.

**SymDOCK.** When the dock files hold an `affine_transformation.txt`, pyDOCK docks into a
symmetric stack (Smith et al., *JCIM* 2024, 64, 425): every pose is also scored against the
symmetry mate that operator makes, poses that clash with their own mate are thrown away, and the
ligand-ligand van der Waals energy joins the score — an `l-l_vdW` column in OUTDOCK and a
`lig_lig_vdw` column in `scores.csv.gz`. `sym_dist_thresh`, `max_lig_lig_vdw` and
`scale_lig_lig_vdw` in INDOCK tune it. Only the numba engine implements it; the Fortran DOCK this
package ships is stock DOCK 3.8 (`--dock-exec` can run a SymDOCK build). See
[`docs/pyDOCK/17-symdock.md`](docs/pyDOCK/17-symdock.md).

In Python, pyDOCK's own functions dock one ligand at a time:

```python
from pydock.dock import load_dockfiles, read_indock, read_db2, dock_ligand

dockfiles = load_dockfiles("bm/dockfiles")
params = read_indock("bm/dockfiles/INDOCK")
for lig in read_db2("ligand.db2.gz"):
    result = dock_ligand(lig, dockfiles, params)       # a DockResult: poses, coordinates, ...
    print(result.status, result.poses[0].total if result.poses else None)
```

and the Fortran DOCK docks files in one run, returning its OUTDOCK (a dict per pose) and poses:

```python
from pydock.dock import wrapper
rows, mol2 = wrapper.dock("bm/dockfiles", ["a.db2.gz", "b.db2.gz"])     # dock_exec=... for dock64
```

Both give DOCK's output (OUTDOCK rows, from pyDOCK `result.outdock_rows()`; mol2 text), which
`pydock.util.writer.ResultWriter` saves as the screen does:

```python
from pydock.dock import format_poses_mol2
from pydock.util.writer import ResultWriter

with ResultWriter("out") as writer:
    for lig in read_db2("ligand.db2.gz"):
        result = dock_ligand(lig, dockfiles, params)
        writer.write(result.outdock_rows("ligand.db2.gz", lig), format_poses_mol2(result, lig))
    writer.commit(["ligand.db2.gz"])       # saved: a rerun can skip it (writer.done)
```

## Examples

`examples/` has commented examples, from the command line (`cli.sh`) and Python (`script.py`),
for blastermaster, DockOpt, ligand building and docking (with ZINC22), using the test receptor
in `tests/`.

## Layout

```
pydock/
  dock/           docking: pyDOCK/ (DOCK 3.8 in numba), wrapper.py (runs the Fortran DOCK),
                  outdock.py (DOCK's output, shared), screen.py (screens)
  prep/protein/   blastermaster/, dockopt/, clean.py
  prep/ligand/    ligand building (MolSanitizer) and its settings
  util/           zinc.py, streaming.py, writer.py, programs.py
  cli.py          the pydock command
native/           sources of DOCK and blastermaster's programs, compiled into pydock/bin/
```

## Development

```
pip install -e ".[dockopt,ligand,test]"   # needs gcc, g++, gfortran, zlib and CMake 3.24+
pytest tests                         # (-m "not network" to skip the tests that go online)
```

`.github/workflows/wheels.yml` builds and tests the wheels of every platform, and publishes them
on a GitHub release.

## License

BSD-3-Clause (LICENSE). The third-party programs built into the package (reduce, dms,
CORE-MATH, QNIFFT) come with their own terms: LICENSE-THIRD-PARTY. NOTICE lists where each part
of the package comes from. MolSanitizer (Apache-2.0), for ligand building, is not part of the
package: the `ligand` extra installs it.
