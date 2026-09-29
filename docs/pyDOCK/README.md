# pyDOCK

> This README is designed as a glanceable but informative guide to the repo,
> geared towards the user — a quick overview, background, and usage to give a
> good starting point. For in-depth technical background, theory, implementation
> details, and edge cases, see [`docs/`](docs/README.md).

## What it is

A clean, readable, vectorized NumPy reimplementation of
[UCSF DOCK 3.8](../disi_pages/DOCK%203.8.txt) (Kuntz et al. 1982; Meng,
Shoichet & Kuntz 1991). The original is ~30 years of accreted Fortran 77;
pyDOCK aims to replace it with code that a contemporary Python programmer can
read end-to-end in an afternoon, while reproducing DOCK 3.8's numbers.

**Current scope: scoring + sampling + rigid-body minimization (no CLI).** Three
things work end-to-end:

- **Scoring.** Given a pose (xyz) and the dockfile grids, compute the four
  reported energy components — electrostatic, van der Waals, ligand polar
  desolvation, ligand apolar desolvation — and their sum.
- **Sampling (matching).** Given a `db2` ligand and a receptor sphere file,
  generate orientations by distance-matrix graph matching, score every
  conformer, and return the ranked poses — the same set DOCK 3.8's `dock64`
  binary produces. This is the docking search itself.
- **Minimization.** DOCK's optional post-matching refinement (`minimize yes`): a
  Nelder–Mead simplex locally optimizes each saved pose over its 6 rigid-body
  degrees of freedom, then re-ranks. On by default; usable standalone
  (`minimize(pose, lig, dockfiles)`) or inside `dock_ligand`. See
  [`docs/14-minimization.md`](docs/14-minimization.md).

Scoring is broadcast NumPy over `(N, 3)` atom arrays; the docking search
(matcher + per-conformer scoring + orientation loop) is compiled with **Numba
`@njit`**. On the real ligand set it is **1.73× faster than the Fortran `dock64`
binary** (median search 77 ms vs 130 ms) while reproducing its numbers. See
[`docs/11-numba-acceleration.md`](docs/11-numba-acceleration.md) for the build and
[`docs/15-kernel-deviations.md`](docs/15-kernel-deviations.md) for what the
kernels do differently from DOCK 3.8 and what each deviation costs in fidelity.

## Status

Both stages verified against DOCK 3.8.

**Scoring** — all 178 test poses across three protomer subsets reproduce DOCK's
reported values to 4 sig figs:

| Component         | Max abs error (kcal/mol) | Mean abs error |
| ----------------- | ------------------------ | -------------- |
| Electrostatic     | 1.5e-3                   | 2.5e-4         |
| Van der Waals     | 6.1e-3                   | 5.3e-4         |
| Polar desolv.     | 4.0e-4                   | 5.5e-5         |
| Apolar desolv.    | 2.7e-5                   | 7.6e-6         |
| **Total**         | **5.2e-3**               | **5.9e-4**     |

The residual ~1e-3 drift on electrostatic and vdW is float32 precompute
accumulation; the solv components are essentially bit-exact. See
[`docs/08-verification.md`](docs/08-verification.md).

**Sampling** — docking B100 from scratch reproduces `dock64` exactly: `matched`
1010, `nscored` 7268, 73 saved poses, all pose set/match indices, score
components to ~2 sig figs (OUTDOCK's print precision), and coordinates to 1e-4 Å.
See [`docs/10-sampling-verification.md`](docs/10-sampling-verification.md).

**Minimization** — Nelder–Mead is FP-chaotic, so the fidelity metric is
distributional, not per-pose. Reminimizing each of 24 ligands' starting poses
**1000× in pyDOCK vs 1000× in a fresh `dock64`** run, the minimized-`Total`
distributions match in center *and* spread (mean |Δ of per-ligand means| =
**0.10 kcal/mol**); the `v = 0` objective reproduces the binary's reported `Total`
to < 0.01 kcal/mol. See [`docs/14-minimization.md`](docs/14-minimization.md) and
`test_cases/minimize/minimize_recap.py`.

**Speed** — the docking search is Numba `@njit`-compiled. Measured over the 702
real `xreal_*` ligands (`test_cases/timing_bench`), per entry, median:

| | pure Python | first `@njit` build | shipped | `dock64` |
| --- | ---: | ---: | ---: | ---: |
| matching | — | 19.4 ms | **5.0 ms** | — |
| scoring | — | 207.1 ms | **73.5 ms** | — |
| **search** | — | 225.7 ms | **77.3 ms** | 130 ms |

pyDOCK was **1.8× slower** than `dock64` and is now **1.73× faster** — a 3.1×
swing — with `matched`/`nscored` identical to the previous build on all 702
entries. (One B100 dock, for reference: ~11.7 s pure Python → 50.7 ms → **12.5
ms**.) The first round's profiling story and per-fix benchmark are in
[`docs/11-numba-acceleration.md`](docs/11-numba-acceleration.md) and
[`docs/12-speed-benchmark.md`](docs/12-speed-benchmark.md); the second round —
depth-first clique enumeration, lazy phi/solv, folded grid affines, scoped
`fastmath` — plus everything tried and reverted is in
[`docs/15-kernel-deviations.md`](docs/15-kernel-deviations.md).

> Benchmark the `xreal_*` full ligands, not B100: B100's grids are cache-resident,
> and several conclusions drawn from it did not survive the real workload.

## Quick start

```bash
uv sync
uv run dock_tests.py        # scoring: 178 poses vs poses.mol2
uv run dock_b100_test.py    # sampling: dock B100 end-to-end vs dock64
uv run mol2_write_test.py   # mol2 writer: byte-exact vs reference poses.mol2
uv run bench_b100.py        # sampling speed vs the 0.05 s dock64 target
```

The docking search requires **`numba`** (the compiled kernels). If `uv add numba`
is slow to resolve in your environment, install it into the venv and run the
scripts with `.venv/bin/python <script>.py` — see
[`docs/11-numba-acceleration.md`](docs/11-numba-acceleration.md) for that and the
one-time JIT-compile / cache behavior.

`dock_tests.py` expected output (truncated):

```
[xreal_0]  scored 67 poses   max abs err total: 2.2e-3
[xreal_+1] scored 50 poses   max abs err total: 5.2e-3
[xreal_-1] scored 61 poses   max abs err total: 3.4e-3
==== combined (178 poses) ====
max abs err (es, vs, ps, as, total): [1.46e-3 6.12e-3 4.00e-4 2.70e-5 5.18e-3]
```

`dock_b100_test.py` expected output (truncated):

```
=== B100 ===
matched:     1010   (DOCK 1010)
nscored:     7268   (DOCK 7268)
saved:         73   (DOCK 73)
  (set,match) index mismatches: 0 / 73
max abs coordinate error vs poses.mol2: 0.0001 Å
RESULT: PASS
```

## Repo layout

```
pyDOCK/                          # the package
├── README.md                    # ← you are here
├── docs/                        # in-depth technical docs (start at docs/README.md)
├── __init__.py                  # public re-exports (scoring + sampling)
├── _fortran_io.py               # big-endian Fortran sequential unformatted reader
├── _precomp.py                  # 8-coefficient trilinear precompute builders
├── grids/                       # receptor dockfile readers (grids + matching spheres)
│   ├── __init__.py              # Dockfiles bundle + load_dockfiles
│   ├── phi.py                   # DelPhi electrostatic potential grid
│   ├── vdw.py                   # vdW A/B grids + atom-type parameters
│   ├── solv.py                  # ligand desolvation occupancy grids
│   └── spheres.py               # MatchingSpheres + read_matching_spheres (.sph)
├── ligand/                      # ligand input readers
│   ├── db2.py                   # db2 atoms + R/X/C/S hierarchy + M/B records
│   └── mol2.py                  # poses.mol2 reader (iter_poses) + writer (write_poses_mol2)
├── sampling/                    # the docking search (matching)
│   ├── params.py                # DockParams + read_indock (INDOCK parser)
│   ├── match.py                 # graph-matching + orient (thin @njit wrappers)
│   ├── dock.py                  # dock_ligand driver + DockedPose + transform_conf + save
│   ├── minimize.py              # minimize() rigid-body pose minimizer (wrapper)
│   └── _kernels.py              # all Numba @njit compute (scorer, matcher, loop, simplex)
└── scoring.py                   # ScoreComponents + score_pose + score_atoms (pure NumPy)

../dock_tests.py                 # scoring verification driver
../dock_b100_test.py             # sampling verification driver (B100 deep-dive)
../mol2_write_test.py            # mol2 writer verification (byte-exact round-trip)
../test_cases/minimize/minimize_recap.py   # minimizer verification (pyDOCK vs dock64)
../bench_b100.py                 # sampling timing + correctness benchmark
../test_cases/                   # dockfiles + built/<subset>/*.db2 + docked/<subset>/poses.mol2
                                 #   + docked/bbs/ (dock64, INDOCK, OUTDOCK logs, poses.mol2)
../dock3/                        # original DOCK 3.8 Fortran source (reference, read-only)
../dock6/                        # DOCK 6 C source (cross-check, read-only)
../disi_pages/                   # local mirror of the UCSF DISI wiki
../literature/                   # canonical DOCK papers + a matching-stage reference
```

## Minimal usage

```python
from pathlib import Path
from pyDOCK import load_dockfiles, read_db2, iter_poses, score_pose

dockfiles = load_dockfiles(Path("test_cases/dockfiles"))  # prints the files it loaded
lig       = read_db2(Path("test_cases/built/xreal_0/L93054.0.N.db2"))[0]  # first molecule

for pose in iter_poses(Path("test_cases/docked/xreal_0/poses.mol2")):
    if pose.name != "L93054":
        continue
    sc = score_pose(pose.xyz, lig, dockfiles)
    print(f"{pose.name}: ES={sc.electrostatic:+.4f}  VDW={sc.van_der_waals:+.4f}  "
          f"PS={sc.polar_desolv:+.4f}  AS={sc.apolar_desolv:+.4f}  "
          f"Total={sc.total:+.4f}")
```

`load_dockfiles` prints the resolved dockfile paths to stdout (pass
`verbose=False` to silence); `print(dockfiles)` gives a one-line-per-file
summary of the bundle at any time.

The atom ordering in the `db2` file is assumed to match the atom ordering in
the `mol2` pose. `dock_tests.py` asserts this per pose.

### Docking a ligand from scratch (sampling)

```python
from pathlib import Path
from pyDOCK import read_db2, read_indock, dock_ligand, load_dockfiles

dockfiles = load_dockfiles(Path("test_cases/dockfiles"))       # grids + matching spheres
params    = read_indock(Path("test_cases/dockfiles/INDOCK"))   # search config

for lig in read_db2(Path("B100.0.N.db2")):                     # any db2: single OR stacked
    result = dock_ligand(lig, dockfiles, params)               # spheres come from dockfiles
    print(result.matched, result.numscored, len(result.poses)) # OUTDOCK footer
    best = result.poses[0]                                     # ranked, best first
    print(best.setnum, best.matchnum, best.total, best.xyz.shape)  # (N, 3) coords
```

`read_db2` returns a `list[Ligand]` of every molecule stacked in the file (DOCK
docks each as its own `mol#`), so the loop above docks **any** db2 — a
single-molecule file is just a 1-element list, and nothing is silently dropped.
Use `read_db2(path)[0]` when you want the one molecule (as in the scoring example
above).

`load_dockfiles` reads the whole `dockfiles/` directory — the four grids **and**
`matching_spheres.sph` — into one `Dockfiles`, resolving each file by a glob of
its default name (so index-suffixed copies like `vdw.bmp_1` in the BBs dockfiles
resolve with no extra arguments). `dock_ligand` matches against
`dockfiles.matching_spheres`; pass `spheres=read_matching_spheres(...)` to dock
against a different sphere set. It returns a `DockResult` (counts + ranked
`DockedPose` list); each pose carries its four score components, `Total`, and the
transformed molecule coordinates.

`DockParams` is a plain mutable dataclass: `read_indock(path)` fills it from an
INDOCK file, a bare `DockParams()` gives the DOCK 3.8 defaults with no file, and
you can tweak any field in place before docking (`params.number_save = 100`).
Every construction echoes the resolved parameter block to stdout — pass
`verbose=False` to silence, or `print(params)` to dump it on demand.

### Saving poses (mol2 writer)

```python
result.write_mol2("poses.mol2", lig)                 # or write_poses_mol2(...)
result.write_mol2("poses.mol2.gz", lig, score_max=params.mol2_score_max)  # DOCK's cutoff
```

`write_mol2` serializes the result to DOCK 3.8's `poses.mol2` format
(`mol2write.f`), reproducing it **byte-for-byte** — verified by round-tripping
~20k reference pose blocks and by an end-to-end dock of B100 (only the documented
float32 score/coordinate drift differs). Pass `score_max=params.mol2_score_max` to
write just the poses DOCK keeps (`Total < mol2_score_maximum`); a `.gz` path is
gzip-compressed. Set `params.per_atom_scores = True` (INDOCK `per_atom_scores yes`)
to add DOCK's per-atom score breakdown to each pose — matched against `dock64` to
the printed precision. See [`docs/13-mol2-writer.md`](docs/13-mol2-writer.md).

### Minimizing a pose

`dock_ligand` already minimizes and re-ranks when `params.minimize` is on (the
default, and what `read_indock` reads from `minimize yes`). To refine one pose
directly:

```python
from pyDOCK import minimize

refined = minimize(best, lig, dockfiles, params, seed=0)  # -> a new DockedPose
print(best.total, "->", refined.total)                    # Total drops to a local min
```

`minimize` runs the rigid-body Nelder–Mead simplex (`dockmin_sim.f`) over the
pose's 6 degrees of freedom and returns a new `DockedPose` with updated components,
`Total`, and coordinates. `seed` picks the simplex's random start — different seeds
explore different local minima, so runs are compared as *distributions*, not
per-pose (see `docs/14`). With `params=None` it uses DOCK's defaults. See
[`docs/14-minimization.md`](docs/14-minimization.md).

## Where to read next

Pick your entry point in [`docs/README.md`](docs/README.md). The docs there are
ordered as a reading path from "what is DOCK?" through "byte-level file formats"
and "how the test harness works" to "the Numba acceleration and how it was
profiled." Read in order for a deep introduction (~1.5 hours); skip to the topic
you need otherwise.

## Roadmap

Done: **scoring** (`docs/09`), **sampling (matching)** (`docs/09`), the
**Numba `@njit` acceleration** — the docking search now runs in ~38 ms/ligand
(`docs/11`–`12`) — the **byte-exact `poses.mol2` writer** including the optional
**`per_atom_scores` breakdown** (`docs/13`), and **rigid-body pose minimization**
(`docs/14`). Remaining, in rough order of expected effort:

- **More docking speed**: the matcher's ~28 ms is now dominated by the clique
  enumeration; the next levers are pruning the enumeration and multi-ligand
  `nogil` threading for batch throughput — see the "Ideas to go further" section
  of [`docs/11-numba-acceleration.md`](docs/11-numba-acceleration.md).
- **Full-set verification + a CLI**: sweep all ~1900 building blocks (loop the
  B100 harness over a subset) and wrap `dock_ligand` in a command-line driver.
- **Bump-map evaluation**: parse the hex bitmap in `vdw.bmp` and add a
  pre-score bump check (`bump_maximum` from INDOCK; effectively off here).
- **Byte-exact OUTDOCK writer**: the `poses.mol2` writer is done
  (`write_poses_mol2` / `DockResult.write_mol2`, `docs/13`); the per-ligand
  OUTDOCK log table is not yet emitted.
- **GIST water displacement**: a separate grid family; INDOCK key `gist_scale`.
- **Internal/strain energy**: per-conformer torsion strain from `db2` set
  records (parsed already; `internal_scale = 0` here, so excluded from Total).
- **Receptor desolvation / hydrophobic / receptor energy**: zero in the
  current test cases; needed for full INDOCK fidelity.
- **Flexible receptor / multi-grid combinations**: DOCK 3.8 supports multiple
  receptor conformations; `score_sets.f` combines them.
- **Dockovalent**: covalent-bond docking variant (`disi_pages/DOCKovalent
  3.7.txt`).

## References

- **DISI wiki** (`disi_pages/`): authoritative for DOCK file formats, INDOCK
  options, and qualitative algorithm descriptions.
- **`dock3/src/`**: the original Fortran 77 implementation. Cited throughout
  the docs by `file:line`.
- **Literature** (`literature/`):
  - Meng, Shoichet & Kuntz, *J. Comp. Chem.* 1991 — original grid-based DOCK
    energy evaluation.
  - Mysinger & Shoichet, *J. Chem. Inf. Model.* 2010 — context-dependent
    ligand desolvation (the theory behind `ldesolv=2`).
  - Coleman et al. 2013 — ligand pose and orientational sampling (DOCK 3.6).
  - Bender et al. 2021 — practical guide to large-scale docking.
