# pyDOCK
![pydock_logo](./media/pyDOCK_logo.png)
pyDOCK is a Python port of UCSF DOCK (currently 3.8) bundled into an all-inclusive package. It is runnable from the command line or Python. pyDOCK includes receptor grid preparation (`blastermaster`, `DockOpt`), sourcing 3D ligands from ZINC22 or building from 2D SMILES (`MolSanitizer`), and docking with `pyDOCK` (DOCK 3.8 in Python/Numba) or the original Fortran DOCK executable.


## Quickstart

Prebuilt wheels with precompiled binaries are available for Linux (`x86_64`, `aarch64`; glibc 2.28+), macOS (`arm64`, `x86_64`), and Windows (`x86_64`). Requires **Python 3.11+**.

**CLI:**

```bash
# Install ucsf-dock
pip install ucsf-dock

# 1. Generate receptor grids and matching spheres
pydock blastermaster run ./setup --rec rec.pdb --lig xtal-lig.pdb

# 2. Query ZINC22 for in-stock 3D ligand bundles
pydock zinc query --in-stock -o zinc_bundles.txt

# 3. Stream and dock ligands into the prepared grids
pydock dock ./setup/dockfiles zinc_bundles.txt -o screen/

```

**Python:**

```python
import pydock

if __name__ == "__main__":
    # 1. Generate receptor grids and matching spheres
    dockfiles = pydock.blastermaster.run("setup", receptor="rec.pdb", ligand="xtal-lig.pdb")

    # 2. Query ZINC22 for in-stock 3D ligand bundles
    query = pydock.zinc.query(in_stock=True)

    # 3. Stream and dock ligands into the prepared grids
    pydock.dock.run(dockfiles, query.urls, out_dir="screen")

```

---

## Generating Grids (blastermaster)

**blastermaster** is a receptor-preparation pipeline used to make receptor grids, matching spheres, and `INDOCK` docking config file. Takes your desired protein-ligand complex split into a receptor PDB (`rec.pdb`) and a crystal ligand PDB (`xtal-lig.pdb`). See [the wiki's essential DOCK theory papers if needed](https://wiki.docking.org/index.php?title=Essential_papers). 

### Notes:
* **Pre-made setups:** You can also download setups from past BKS lab large docking campaigns at [lsd.docking.org](https://lsd.docking.org).
* **Automatic protein prep/cleanup:** By default, input PDBs are cleaned: waters and hetero groups are stripped (keep specific ones with `--keep-het ZN MG`), hydrogens are removed and rebuilt with `reduce`, ACE/NMA caps are fixed, and residues/insertion codes are renumbered. Pass `--no-clean` to use your files as-is. We recommend carefully assigning pocket protonation and tautomer states, and trying multiple models. See: [protein preparation](https://docs.docking.org/protein_preparation.html).
* **Default matching spheres:** Uses ligand heavy atoms plus surface-dotting spheres (40 total).
* **Docking to an apo structure:** By default, DOCK's pipeline does not support apo-structure docking. However, you can work around this by providing a single floating carbon atom as your `xtal-lig.pdb` placed at the center of your desired binding site, or a cofolded structure with AlphaFold3, Boltz-2, etc. Native apo support is on our to-do list... sorry for the inconvenience.

> **Best practices:** Default settings are great for viewing potential binding poses and getting started. However, prospective campaigns benefit from careful receptor preparation and retrospective validation against known actives and decoys. See [A Practical Guide to Large-Scale Docking](https://doi.org/10.1038/s41596-021-00597-z) for a full walkthrough.

```bash
# 1. Create a job and edit setup/blastermaster_config.yaml
pydock blastermaster new setup/ --rec rec.pdb --lig xtal-lig.pdb
pydock blastermaster run setup/

# Or run in one step with default settings:
pydock blastermaster run ./setup --rec rec.pdb --lig xtal-lig.pdb
```

A standard setup takes **10–30 minutes** and outputs `setup/dockfiles/` (grids, `INDOCK`, `rec.pdb`, `rec.crg.pdb`, `xtal-lig.pdb`, and `settings.yaml`).

### Optimizing Grids (DockOpt)

Historically, default setups often underperform in prospective campaigns. You can manually tune low-dielectric boundaries (both electrostatic and desolvation) and matching spheres, or automate this with **DockOpt**.

DockOpt optimizes grid and `INDOCK` parameters by maximizing enrichment of known binders (actives) over presumed or known decoys (see [DUDE-Z / decoy generation](https://doi.org/10.1021/acs.jcim.0c00598)).

* **Inputs:** Requires pre-built `.tgz` ligand bundles for actives and decoys (see Sourcing 3D Ligands section below). Property-matched decoys can be generated at [tldr.docking.org](https://tldr.docking.org).
* **Search space:** Scans matching sphere perturbations and ES/DS thin-sphere distances defined in `optimize_job/config.yaml`.

```bash
pydock dockopt new optimize_job/ --rec rec.pdb --lig xtal-lig.pdb --actives actives.tgz --decoys decoys.tgz
pydock dockopt run optimize_job/ -j 4                  # Run locally on 4 cores
pydock dockopt run optimize_job/ --scheduler slurm     # Or submit on cluster scheduler (slurm, sge)
```

By default, DockOpt evaluates **160 configurations** in two stages:

1. 20 matching sphere perturbations.
2. The best spheres expanded across 14 × 10 electrostatic and desolvation thin-sphere distance boundaries.

Each configuration takes **10–30 minutes**, so consider narrowing the parameter space on a local machine. On a cluster, you can run a full grid search (2,800 configurations; see `examples/dockopt/hpc.yaml`).

**Outputs:**

* `optimize_job/results.csv` — LogAUC / ROC enrichment metrics for each configuration.
* `optimize_job/report.html` — Consolidated HTML summary report.
* `optimize_job/best_retrodock_jobs/` — Ready-to-use `dockfiles/` for the top-performing setups.

---

## Sourcing 3D Ligands

UCSF DOCK docks pre-built 3D ligand conformers stored in the hierarchical **DB2** format ([DOI: 10.2174/1568026054637683](https://doi.org/10.2174/1568026054637683)). You can either build your own from 2D SMILES or stream pre-built libraries from ZINC22.

### Building from 2D SMILES

`pydock ligand build` converts SMILES into DB2 files using [MolSanitizer](https://github.com/Carlssonlab/MolSanitizer). It enumerates predicted protomers and tautomers at pH 7.4 and unspecified stereoisomers, generating conformers with `srETKDGv3` and per-atom partial charges/desolvation values with `AMSOL`.

```bash
pydock ligand build 'CN(C)CCc1cnc2ccccc12' -o ligand.db2            # Single ligand (.db2.gz, .sdf, .mol2 also supported)
pydock ligand build ligands.smi -o ligands.db2.gz -j 4              # Batch build ("{smiles} {name}" per line)
pydock ligand build 'CN(C)CCc1c[nH]c2ccccc12' --as-is               # Build as given (no protonation/tautomers)

```

Default settings follow the standard building settings (`pydock/prep/ligand/default_ligand_config.yaml`). Override any MolSanitizer option with `--config my_config.yaml`.

> **Citation:** If you use ligand building, please cite MolSanitizer: Lam, T.-P.; Pach, S.; et al. *ChemRxiv* **2026**, [DOI: 10.26434/chemrxiv.15010189/v1](https://doi.org/10.26434/chemrxiv.15010189/v1).

### Streaming from ZINC22

ZINC22 ([paper](https://doi.org/10.1021/acs.jcim.2c01253) and [website](https://cartblanche.docking.org)) provides pre-calculated 3D conformers for in-stock and make-on-demand compounds. `pydock zinc query` lists matching bundles by heavy-atom count (`--hac`), cLogP (`--logp`), charge (`--charge`), and [ZINC22 layers](https://wiki.docking.org/index.php?title=ZINC22:Layers) without downloading anything. It reports estimated molecule counts (from CartBlanche, typically ~2–3× inflated), exact AWS download sizes, and extracted sizes.

```bash
# Get all in-stock molecule bundle paths to stream
pydock zinc query --in-stock -o bundles.txt

# Get in-stock and make-on-demand molecules (HAC 20, cLogP 1–2, charge -1/0/+1)
pydock zinc query --hac 20 --logp 1 2 --charge -1 0 1 -o bundles.txt

# Optional: download bundles locally (automatically handled for on-the-fly streaming)
pydock zinc download bundles.txt -o bundles/

```

Bundles stream at no cost from AWS by default (`s3://zinc3d`, no account required) or from `files.docking.org` via `--source https`. Bundle lists downloaded from interactive CartBlanche, ZINC20, or ZINC15 websites are also supported. Run `pydock zinc --help` for more detail.

---

## Docking

```bash
pydock dock DOCKFILES LIGANDS... [-o DIR] [--engine numba|fortran] [-j N] [--no-poses] [--outdock]

# Example
pydock dock setup/dockfiles bundles.txt -o docking_output/ -j 8
```

**Arguments & Flags:**

* `DOCKFILES` — Directory containing receptor grids and `INDOCK` from `blastermaster` or `DockOpt`.
* `LIGANDS` — `.db2` / `.db2.gz` files, `.db2.tgz` bundles, directories, `s3://` or `https://` URLs (for on-the-fly ZINC streaming), or text files listing any of these.
* `-o DIR` — Output directory.
* `-j N` — Number of concurrent cores to use.
* `--engine` — `numba` (`pyDOCK`, default) or `fortran` (original DOCK 3.8 executable). Use `--dock-exec PATH` to run a custom DOCK binary.
* `--no-poses` — Skip writing `poses.mol2.gz` and save scores only. You can threshold pose saving by score in the `DOCKFILES/INDOCK` file.
* `--outdock` — Also write a traditional `OUTDOCK` file for downstream tools that expect it.

**Outputs:**

* `DIR/scores.csv.gz` — Compressed table of scores with energy term breakdown.
* `DIR/poses.mol2.gz` — Docked poses in DOCK's `.mol2` format.
* **Resumable:** Results are saved as each ligand source finishes, so re-running the exact same command resumes an interrupted screen.

> **SymDOCK:** A prototype implementation of [SymDOCK](https://doi.org/10.1021/acs.jcim.3c01749) is included (triggered automatically when `affine_transformation.txt` is present in `DOCKFILES`). It has not been extensively tested—use at your own discretion.

### Scoring a Pose

You can score a ligand pose that is already placed in the protein's pocket using `pydock score`.

```bash
pydock score setup/dockfiles pose.mol2                    # build desolvation and partial charges on the fly
pydock score setup/dockfiles pose.mol2 --db2 ligand.db2   # or take them from a built db2 you already have
```

---

## Python API & Scripting

All CLI workflows are available directly from Python:

```python
import pydock

# 1. Prepare receptor grids
dockfiles = pydock.blastermaster.run("setup", receptor="rec.pdb", ligand="xtal-lig.pdb")

# 2. Build a ligand from SMILES
pydock.ligand.build("CN(C)CCc1cnc2ccccc12", "ligand.db2.gz")

# 3. Run a docking screen
pydock.dock.run(dockfiles, ["ligand.db2.gz"], out_dir="docking_output")

```

For fine-grained, per-ligand control:

```python
from pydock.dock import load_dockfiles, read_indock, read_db2, dock_ligand

dockfiles = load_dockfiles("setup/dockfiles")
params = read_indock("setup/dockfiles/INDOCK")

for lig in read_db2("ligand.db2.gz"):
    result = dock_ligand(lig, dockfiles, params)
    print(result.status, result.poses[0].total if result.poses else None)

```

See `examples/` for complete CLI (`cli.sh`) and Python (`script.py`) examples covering `blastermaster`, `DockOpt`, ligand building, and ZINC22 docking.

### Package Layout

```text
pydock/
  dock/           pyDOCK/ (DOCK 3.8 in Numba), wrapper.py (Fortran DOCK),
                  outdock.py (shared output parsing), screen.py (screening),
                  pose.py (scoring placed poses)
  prep/protein/   blastermaster/, dockopt/, clean.py
  prep/ligand/    ligand building (MolSanitizer) and default settings
  util/           zinc.py, streaming.py, writer.py, programs.py
  cli.py          the pydock CLI entry point
native/           C/C++/Fortran sources compiled into pydock/bin/

```

---

## Development

```bash
pip install -e ".[test]"                  # Requires gcc, g++, gfortran, zlib, and CMake 3.24+
pytest tests                              # Add -m "not network" to skip online tests

```

Platform wheels are built, tested, and published on GitHub releases via `.github/workflows/wheels.yml`.

## Additional Resources
- **[UCSF DOCK Documentation](https://docs.docking.org/)** — Useful manual for large-scale docking screens, including the [Protein Preparation](https://docs.docking.org/protein_preparation.html) guide.
- **[Docking.org Wiki](https://wiki.docking.org/)** — Community documentation, [Essential DOCK Theory Papers](https://wiki.docking.org/index.php?title=Essential_papers), and [ZINC22 Layers](https://wiki.docking.org/index.php?title=ZINC22:Layers).
- **[A Practical Guide to Large-Scale Docking](https://doi.org/10.1038/s41596-021-00597-z)** — Best practices for receptor prep, grid tuning, and prospective screening.
- **[CartBlanche / ZINC22](https://cartblanche.docking.org)** — Interactive browser for querying and downloading ZINC22 3D ligand tranches (files also mirrored at [files.docking.org](https://files.docking.org)).
- **[LSD (Large Scale Docking)](https://lsd.docking.org)** — Pre-made receptor setups and results from past BKS lab docking campaigns.
- **[TLDR](https://tldr.docking.org)** — Web service for generating property-matched decoys and other workflows.
- **[MolSanitizer](https://github.com/Carlssonlab/MolSanitizer)** — Open-source 2D-to-3D ligand preparation tool used by `pydock ligand build`.
- Non-DOCK3.8 manuals, but still useful: [DOCK4.0](https://dock.compbio.ucsf.edu/Old_Versions/dock4.0_manual.pdf), [DOCK5.4](https://dock.compbio.ucsf.edu/Old_Versions/DOCK_5/DOCK_v5.4.0.htm), [DOCK6.13](https://dock.compbio.ucsf.edu/DOCK_6/dock6_manual.htm)

## License

UCSF DOCK 3, UCSF DOCK 6, and this package are licensed under BSD-3-Clause (`LICENSE`). Bundled third-party binaries (`reduce`, `dms`, `CORE-MATH`, `QNIFFT`) are governed by their respective licenses that you are responsible for reviewing and determining whether your use, modification, or redistribution of this package and the programs it contains complies with all of the licenses (`LICENSE-THIRD-PARTY`). `MolSanitizer` (Apache-2.0) is an external dependency, installed with `ucsf-dock`.
