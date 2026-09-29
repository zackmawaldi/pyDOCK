# 01 — DOCK 3.8 background and where pyDOCK fits

This doc gives you the 30,000-foot view of what DOCK 3.8 does and bounds
exactly which slice pyDOCK reimplements. Read it once and the rest of the
docs slot into place.

## The docking problem and DOCK's answer

Given a rigid protein receptor and a small-molecule ligand library, find the
ligands that bind best and predict the binding pose. DOCK's algorithm has
been the same in outline since Kuntz et al. 1982:

1. **Matching spheres** — represent the binding pocket by a small set of
   "negative-image" spheres (`disi_pages/Sphere Matching.txt`). Pose
   generation is enumerated by matching ligand-atom triplets against
   sphere triplets and computing a rigid superposition.
2. **Energy scoring on a grid** — precompute the receptor's electrostatic
   potential, vdW dispersion/repulsion, and ligand desolvation context as
   3D grids before docking starts. Then scoring any pose is just N atom
   samples against precomputed potentials — O(N), not O(N · M_receptor)
   (Meng, Shoichet & Kuntz 1991).
3. **On-the-fly minimization** — locally minimize each pose against the
   same grids (skipped in the POC).

For each ligand, DOCK enumerates thousands of poses, scores each, keeps the
best, and emits an entry to `poses.mol2`. The four energy components and
their sum are written into a `##########` comment block at the top of each
entry (`dock3/src/mol2sav.f:15-26`) — these are exactly the numbers pyDOCK
must reproduce.

## What's inside DOCK 3.8

The repo is `dock3/` at the root. Key entry points (Fortran 77):

- `dokw.f` — INDOCK parser: reads the human-readable config file and maps
  it into the `options` struct used everywhere else.
- `dock.f` / `dockmain.f` — top-level driver: outer loop over ligand
  database, inner enumeration over matching-sphere triplets.
- `phiscore.f`, `chemscore.f`, `solvation_score.f` — the three scoring
  kernels (electrostatic, vdW, desolvation). pyDOCK's `scoring.py` is a
  vectorized port of these.
- `grid_reader.f` — readers for every dockfile grid. pyDOCK's `grids/*.py`
  is the equivalent.
- `db2formats.f` — the column layouts for the `db2` ligand format.
- `score_sets.f` — combines per-conformer scores into per-set scores; the
  final Total Energy lives here (`score_sets.f:381-389`).

DOCK 3.8 has accreted 30 years of features: covalent docking
(`disi_pages/DOCKovalent 3.7.txt`), GIST water displacement
(`disi_pages/DOCK 3.7 with GIST tutorials.txt`), strain filtering
(`disi_pages/UCSF Strain Filtering.txt`), flexible-receptor multi-grid
combinations (`disi_pages/DOCK 3.6.txt`). All of these stack additively
into the total energy formula, with INDOCK keys to scale or disable them.

## INDOCK and the options pyDOCK assumes

DOCK's behavior is configured by a flat key/value file called `INDOCK`
(`disi_pages/INDOCK 3.8.txt`). The parser at `dock3/src/dokw.f` reads it
keyword-by-keyword. For pyDOCK, the test cases ship with one specific
INDOCK and pyDOCK assumes those settings:

- `ligand_desolvation volume` → `ldesolv = 2` (`dokw.f:218-235`). This
  selects *context-dependent* ligand desolvation using the volume-occluded
  grids (`ligand.desolv.heavy`, `ligand.desolv.hydrogen`). The alternatives
  are `full` (`ldesolv=1`, every atom 100% desolvated) and `qnifft`
  (`ldesolv=3`, Poisson-Boltzmann re-solvation, requires `qnifft`-style
  per-atom files).
- All scales = 1.0 (`vdw_scale`, `es_scale`, `lig_polar_solv_scale`,
  `lig_apolar_solv_scale`).
- `internal_scale = 0.0` — no per-pose strain term.
- `flexible_receptor = no` — single receptor conformation.
- `bump_maximum = 100` — effectively disables bump-map pre-filtering, so
  pyDOCK ignores the `vdw.bmp` bitmap body.

Out-of-scope components (`gist_scale`, `receptor_desolvation_scale`,
`receptor_hydrophobic_scale`, `internal_scale`, receptor flex) are zero in
the test poses' `##########` blocks, so the four pyDOCK components sum to
the reported `Total Energy` exactly.

## pyDOCK's scope

Originally the highlighted node below (scoring). **Sampling — matching spheres
and orientation enumeration — is now implemented too** (see
[`09-sampling-matching.md`](09-sampling-matching.md)); only bump-map
pre-filtering and on-the-fly minimization remain out of scope. The diagram
reflects the original POC boundary; read it as "scoring was first, sampling
came next, minimization is still pending."

```
DOCK 3.8 outer loop
├── ligand DB iteration   ──►  read_db2 (pyDOCK ligand/db2.py)
├── matching spheres                        [out of scope]
├── orientation enumeration                 [out of scope]
├── per-pose:
│   ├── bump-map check                      [out of scope]
│   ├── SCORING  ◄── pyDOCK.score_pose      ◄── this POC
│   │     ├── phi (electrostatic)
│   │     ├── vdW (A − B)
│   │     ├── polar desolvation
│   │     └── apolar desolvation
│   └── minimization                        [out of scope]
└── poses.mol2 output     ──►  iter_poses (read back what DOCK wrote)
```

Because DOCK writes the component breakdown into every `poses.mol2` entry,
we can verify pyDOCK against any docked test set without re-running DOCK —
pyDOCK loads the dockfiles, the db2, and the mol2 xyz, scores, and compares
to the numbers in the mol2 header. See `08-verification.md`.

## Further reading

- `disi_pages/DOCK Overview.txt`, `disi_pages/DOCK 3.8.txt` — qualitative
  algorithm overview.
- `disi_pages/INDOCK 3.8.txt` — the full INDOCK option reference.
- Meng, Shoichet & Kuntz 1991 (`literature/Automated Docking with Grid-Based
  Energy Evaluation - 1991.txt`) — original justification for grid-based
  scoring.
- Bender et al. 2021 (`literature/A practical guide to large-scale docking
  - 2021.txt`) — modern best-practice docking protocol; useful context for
  why the algorithmic choices are what they are.
