# 10 — Sampling verification (the B100 deep-dive)

This doc describes `dock_b100_test.py`, the end-to-end harness that proves
pyDOCK's sampling reproduces DOCK 3.8. Where `08` verifies *scoring* against a
precomputed pose, this verifies the *whole pipeline* — matching spheres →
orientation search → per-conformer scoring → top-N save — against the numbers the
`dock64` binary actually wrote. Read `09` first for what the pipeline does.

## Why a single-ligand deep-dive

The strongest possible test of sampling isn't "the average score is close" — it's
"one ligand reproduces *exactly*, in every observable DOCK exposes." If the match
count, the conf-scored count, the saved-pose count, every pose's set/match
indices, every score component, and every atom coordinate all match for one
molecule, the port is faithful. B100 (`xreal_0`) is that molecule: 25 atoms, 15
heavy, 11 rigid match spheres, 15 confs, 4 sets.

## What DOCK left us to check against

For each docked ligand the Fortran run produced two artifacts:

- **`xreal_0_BBs_outdocks/B100_OUTDOCK.0`** — the per-ligand OUTDOCK log. Its
  footer gives `matched` and `nscored`; its table has one row per **saved** pose
  (73 rows for B100) with columns `setnum matnum rank charge elect gist vdW psol
  asol tStrain mStrain rec_d r_hyd Total`. Note `Total = elect + vdW + psol + asol`
  (strain excluded; see `09`).
- **`xreal_0_BBs_poses.mol2`** — the **written** poses (those with `Total <
  mol2_score_maximum = 100`, so 44 of B100's 73), each with its full 3D
  coordinates and a `##########` header echoing the same scores plus the matched
  clique (`OXR` receptor spheres, `OXS` ligand atoms).

The `OXR`/`OXS` fields are gold for debugging: they are the *exact clique* DOCK
matched, so you can feed them to `orient` in isolation and confirm your transform
reproduces DOCK's coordinates without re-running the whole search.

## The harness

`dock_b100_test.py` at the repo root:

1. Loads the BBs dockfiles by their INDOCK-suffixed names (`*_7`, `*_1`, `*_8`),
   building the `Dockfiles` explicitly to pin exact files. (`load_dockfiles` now
   resolves suffixed names by globbing, so `load_dockfiles(dockfiles_dir)` also
   works here; the harness keeps the explicit construction for pinpoint control.)
2. `read_indock`, `read_matching_spheres`, `read_db2(B100.0.N.db2)`.
3. `dock_ligand(lig, dockfiles, params, spheres=spheres)`.
4. Parses the OUTDOCK table and the B100 `poses.mol2` block.
5. Compares, and prints a PASS/CHECK verdict.

Run it: `uv run dock_b100_test.py` (~20 s; pure-Python matcher).

## What it checks and the current result

| Check | pyDOCK | DOCK 3.8 |
| --- | --- | --- |
| `matched` (orientations) | 1010 | 1010 |
| `nscored` (confs scored) | 7268 | 7268 |
| saved poses | 73 | 73 |
| `(setnum, matchnum)` per rank | 0 mismatches / 73 | — |
| max score error, top-10 poses | ~0.004 kcal/mol | — |
| max score error, all 73 | ~0.035 kcal/mol | — |
| written poses (`Total < 100`) | 44 | 44 |
| max coordinate error | 1e-4 Å | — |

Every saved pose's set/match indices match, and coordinates are essentially
bit-exact. The residual score errors are almost entirely **OUTDOCK's 2-decimal
rounding** (the log prints `%.2f`); the top poses — the ones docking cares about —
agree to ~4e-3 kcal/mol, the same float32-precompute drift documented in `08`.
The slightly larger ~0.035 max sits on a high-energy pose (Total ≈ +265) where a
1e-4 Å coordinate difference moves the steep vdW term a few hundredths — negligible
at that energy.

## Reading the numbers

- **`matched` exact** ⇒ the seed loop, adaptive tolerance, clique enumeration,
  dedup, and the float32 distance boundary are all faithful (a float64 comparison
  drifts this).
- **`nscored` exact** ⇒ the outside-grid gating and the "confs, not atoms" counting
  are correct — an emergent geometric check across all 1010 orientations.
- **saved = 73 exact** ⇒ the `save_set_score` strict-inequality tie rule is right
  (a naive top-N would return 100).
- **`matchnum` aligned** ⇒ pyDOCK enumerates orientations in DOCK's exact order.
- **coords 1e-4 Å** ⇒ `orient` (Hermans–Ferro) and the transform match DOCK, not
  just some least-squares optimum.

## If a check fails on a new ligand

| Symptom | Look at |
| --- | --- |
| `matched` off by a few | float32 vs float64 in `_sphs_from_dists`/`_other_dist_check`; the seed-loop order; `run_matching` stop logic. |
| `matched` way off / 0 | `match_xyz` came from the wrong records; `disl`/`disr` swapped; `minnodes/maxnodes` clamp. |
| `nscored` off | outside-grid box (`grid_limits`); counting atoms instead of confs; rigid-gate short-circuit. |
| saved count off but scores fine | the `_save_set_score` tie rule (strict `<`, drop-on-tie-with-worst, cap at `nsav`). |
| scores off but coords fine | the scoring kernel (see `07`/`08`); wrong per-atom property slice for a conf. |
| coords off (≫1e-3 Å) | `orient` (did someone swap in Kabsch?); the transform formula; `coml`/`comr` roles; **the `db2` X-record field offset** (scrambles conformers while leaving `matched` correct — the highest-value single check). |
| all scores shifted by strain | `internal_scale` isn't 0, or strain got added to `Total`. |

The `OXR`/`OXS` isolation test (feed DOCK's own clique to `orient`, transform,
compare to the mol2 coords) separates "matching didn't generate this orientation"
from "the transform is wrong" in one step.

## Extending verification

- **More ligands, same style.** Point the harness at another `B*/L*` db2 +
  its `*_OUTDOCK.*` + the subset `poses.mol2`; the parse/compare logic is
  ligand-agnostic. A loop over a subset (like `dock_tests.py`'s `SUBSETS`)
  gives aggregate stats across the ~1900 building blocks.
- **Protomer stacking.** Some `db2` files hold multiple entries; `read_db2`
  returns them all as a `list[Ligand]`, so a multi-entry ligand is just a loop
  over the result (each is a separate `molct` in DOCK).
- **Speed.** The pure-Python matcher is the bottleneck for a full-set sweep;
  the `@njit` pass (see `09`, "Numba-readiness") is the intended fix.

## Pointers

- `dock_b100_test.py` at repo root; `pyDOCK/sampling/` under test.
- Test data: `test_cases/docked/bbs/` (OUTDOCK logs, `poses.mol2`, `dockfiles/`,
  the `dock64` binary and its `INDOCK`) and
  `test_cases/bbs/extra_confs_building/extracted/xreal_0_BBs/` (the input db2s).
- Theory + implementation: `09-sampling-matching.md` and
  `../../literature/DOCK3.8_ligand_matching_implementation.md`.
