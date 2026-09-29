# 14 — Post-matching pose minimization

This doc covers pyDOCK's **rigid-body pose minimizer** — DOCK 3.8's optional
`minimize yes` step that locally refines each sampled pose before it is scored and
ranked. It sits on top of the sampling stage (`09`) and reuses the fused scorer
(`11`) unchanged. Read `09` first for how poses are produced; this doc is what
happens to them afterward.

The from-scratch theory/algorithm guide (math, defaults, RNG, reference
pseudocode, reproducibility notes) lives at
[`../../minimize/README.md`](../../minimize/README.md); this doc is the pyDOCK
implementation and its validation. Both cross-check every claim against the Fortran
in `dock3/src/`.

## What it is and where it sits

After sampling fills the top-`number_save` poses for a ligand, DOCK optionally runs
a **Nelder–Mead simplex** on each one, re-scores, and re-ranks
(`dock3/src/search.f`, `minimize .eq. 1` branch). The point is that reported
energies land at a local minimum, so sampling can be coarser. It is **rigid-body**:
the ligand's internal conformation is frozen; only its 6 whole-body degrees of
freedom move. It is separate from the Monte-Carlo minimizer (`dockmin_mc.f`, the
commented-out `mc_*` INDOCK block).

Call chain in DOCK: `run_minimizer` (`minimizer.f`) → `dockmin_sim`
(`dockmin_sim.f`, the restart loop) → `sim_simplex` (`sim_simplex.f`, Nelder–Mead)
→ `sim_energy` (`sim_energy.f`) → `euler2rot` (`euler2rot.f`) + `rigid_min`
(`rigid_min.f`) → `transfm_conf` + the scoring modules.

## The optimization problem: 6-DOF rigid body

The minimizer searches a 6-vector `v` of *deltas* on top of the incoming pose
(`dock3/src/optionstype.f`: `nvar = 6`):

| index  | meaning                | units | v = 0 is …          |
| ------ | ---------------------- | ----- | ------------------- |
| v[0:3] | Euler angles φ, θ, ψ   | deg   | the incoming pose   |
| v[3:6] | translation Δx, Δy, Δz | Å     |                     |

**Parameterization** (`euler2rot.f`, `transfm_conf.f`). A pose is defined by three
quantities fixed for the whole minimization — `lig_center` (ligand clique centroid, the
rotation center), `rotation_base` (the incoming pose's rotation), and `rec_center_base` (the
incoming pose's translation) — plus the delta `v`:

```
rot_delta  = euler_zxz(v[0], v[1], v[2])     # ZXZ Euler matrix (v[:3] in degrees)
rotation   = rot_delta @ rotation_base       # increment first, then base
rec_center = rec_center_base + v[3:6]
x'         = rec_center + rotation @ (x - lig_center)   # per atom of the frozen conformation
```

At `v = 0`, `rot_delta = I`, so `x'` is exactly the incoming pose. The rotation
`rot_delta` therefore pivots the whole ligand about `rec_center_base` (the receptor clique
centroid) — this is the ZXZ convention of `euler2rot.f`, reproduced in
`pyDOCK/sampling/_kernels.py:_euler_zxz`. Getting the composition order (`rot_delta @
rotation_base`, not `rotation_base @ rot_delta`) or the recenter-on-`lig_center` wrong silently produces
wrong poses.

`DockedPose` carries `lig_center`, `rec_center`, `rotation` (`sampling/dock.py`) precisely so a
saved pose is a complete, re-minimizable description of its transform.

## The objective function

`sim_energy(v)` builds `rot`/`comr` from `v`, transforms the chosen conformer
set's atoms, and returns the DOCK setscore (`rigid_min.f`). pyDOCK uses its own
convention (matching the sampling `Total`, `docs/02`):

```
total = elec_scale·ΣvdW + vdw_scale·ΣvdW … (per-conf sums) · scale factors
      = elec_scale·elec + vdw_scale·vdw + desolv_scale·(polar_desolv + apolar_desolv)     # strain excluded
```

Two hard constraints, both returning `+∞` so the simplex is repelled back in-bounds
(`rigid_min.f:174-200`):

- **Out of grid** — any atom leaves the scoring box → `huge(0.0)`.
- **Bump** — any conf's vdW exceeds `bump_maximum` → `huge(0.0)`.

pyDOCK reuses the verified fused scorer for this: `_sim_energy`
(`_kernels.py:_sim_energy`) loops the set's confs calling `_score_conf_kernel`
(`docs/11`) with `lig_center`, `rec_center = rec_center_base + Δt`, `rotation = euler(v)·rotation_base`, and returns
`_BIG_ENERGY` (a large *finite* sentinel — `1e30`, not `inf`, so the simplex
centroid average never produces a NaN) if any conf is `OUTSIDE`/`BUMPED`. **No new
scoring math** — the objective is the sampling scorer evaluated at a perturbed
transform.

## The algorithm: Nelder–Mead simplex + restarts

Derivative-free downhill simplex (Numerical Recipes "amoeba"), wrapped in an
improvement-gated restart loop. In 6-D a simplex has 7 vertices, each a candidate
`v`. pyDOCK ports both Fortran routines into one compiled driver,
`_kernels.py:_minimize_pose_kernel`.

**Initial simplex** (`dockmin_sim.f:211-244`): vertex 0 = the incoming pose
(`v = 0`); the other 6 vertices are `v0 + step·U(-1, 1)` per coordinate, with
`step = sim_rotstep (5°)` for the rotation dims and `sim_trnstep (0.2 Å)` for the
translation dims.

**Simplex moves** (`sim_simplex.f`): standard reflect (α=1.0) / expand (γ=2.0) /
contract (β=0.5) / shrink (0.5) on the worst vertex, coefficients hard-coded in
`setdef.f` (`_kernels.py:_NM_ALPHA/_NM_BETA/_NM_GAMMA`). Two DOCK-specific details
pyDOCK reproduces exactly:

- **Convergence is absolute**: stop when `|E_worst − E_best| < sim_cnvrge (0.1)` —
  not the fractional NR test. Also stop when `iter == sim_itmax (500)`.
- **`iter` is cumulative across restarts** — the 500-iteration cap bounds the whole
  minimization, not each simplex.

**Restart loop** (`dockmin_sim.f:1300`): after a simplex converges, rebuild a fresh
random simplex around its best vertex and run again; repeat while
`(E_old − E_new) ≥ sim_need_to_restart (1.0)` and `iter < sim_itmax`. This
re-randomizes to escape shallow structure; the count is improvement-gated, not
fixed.

Each of the `number_save` poses is minimized once, then the refined poses are
re-ranked by `Total` (`search.f`, `ligscoretype.f:save_set_score`).

## Parameters

INDOCK keywords (`dock3/src/dokw.f`; example in `test_cases/dockfiles/INDOCK`) map
to `DockParams` fields (`sampling/params.py`). **pyDOCK defaults minimization ON**
with DOCK's defaults; the sampling test dockfiles set `minimize no` explicitly, so
the B100 verification path is unchanged.

| INDOCK key            | `DockParams` field    | default  | meaning |
| --------------------- | --------------------- | -------- | ------- |
| `minimize`            | `minimize`            | on       | master on/off (`yes`/`no`) |
| `sim_itmax`           | `sim_max_iter`          | 500      | cumulative iteration cap |
| `sim_trnstep`         | `sim_translation_step`  | 0.2      | initial translation kick (Å) |
| `sim_rotstep`         | `sim_rotation_step`     | 5.0      | initial rotation kick (deg) |
| `sim_need_to_restart` | `sim_restart_threshold` | 1.0      | min improvement (kcal) to restart |
| `sim_cnvrge`          | `sim_converge_tol`      | 0.1      | convergence spread (kcal) |
| `min_cut`             | `min_cut`             | 1.0e15   | skip poses scoring above this |
| `iseed`               | `iseed`               | 777      | simplex RNG seed |

The Nelder–Mead α/β/γ are hard-coded in `_kernels.py`, not INDOCK-settable
(matching `setdef.f`).

## Numba kernel

Three `@njit(cache=True)` functions in `sampling/_kernels.py`, in the module's
scalar-loop / raw-array style (`docs/11`):

- **`_euler_zxz(phi, theta, psi)`** — ZXZ Euler angles (degrees) → 3×3 matrix; a
  line-for-line port of `euler2rot.f`.
- **`_sim_energy(v, lig_center, rec_center_base, rotation_base, …)`** — the objective: build `rotation`/`rec_center`,
  loop the set's confs through `_score_conf_kernel`, sum with the scale factors,
  gate to `_BIG_ENERGY`.
- **`_minimize_pose_kernel(…)`** — the restart loop with the Nelder–Mead inner loop
  inlined (so the big scoring-argument bundle appears on only two signatures).
  Returns `(best_delta, total, elec, vdw, polar_desolv, apolar_desolv, rotation_final, rec_center_final, n_iter)`.

The RNG is Numba's `np.random`, seeded per call — enough for **distribution-level**
parity, which is all that matters (see Validation). It does *not* reproduce
nvfortran's LF(17,5) bit-stream — `minimize/README.md §5` documents that generator
(and a verified Python port) if bit-exact matching is ever needed, and §7 explains
why bit-exactness against a `-Mfprelaxed` binary is impractical anyway.

## Public API

```python
from pyDOCK import minimize

refined = minimize(pose, lig, dockfiles, params=None, seed=0)   # -> a new DockedPose
```

`minimize` (`sampling/minimize.py`) is a thin wrapper: it gathers `pose.setnum`'s
conformer set from `lig`, unpacks the grids, calls `_minimize_pose_kernel`, and
returns a new `DockedPose` with updated component scores, `Total`, coordinates, and
`rec_center`/`rotation`. Strain is carried through unchanged (rigid body → constant). Poses
above `min_cut` are returned as-is.

Inside docking, `dock_ligand` (`sampling/dock.py`) runs this automatically when
`params.minimize` is on: every saved pose is minimized (seed = `iseed`), then the
list is re-sorted by `Total` and re-ranked — faithful to `search.f`. With the
default `number_save 1` this is one minimization per ligand.

## Validation — distribution parity vs `dock64`

Nelder–Mead is **FP-chaotic**: a sub-ULP difference flips a reflect-vs-contract
branch and the search settles in a different shallow minimum. pyDOCK is float64;
the binary is float32 with aggressive codegen — so individual minimized poses are
*not* expected to match bit-for-bit (`minimize/README.md §7`). The right test is
distributional: reminimize the *same* starting pose many times on each side and
compare the distributions of minimized `Total`.

`test_cases/minimize/minimize_recap.py` does this for 24 ligands (three protomer
charge subsets). For each ligand it takes the binary's un-minimized pose
(`no_min.mol2`), reconstructs it in pyDOCK (posed coords + `bmp` typing from the
`db2`, pivot = the pose's `OXR` receptor-clique centroid), runs `minimize` 1000×,
and runs a fresh `dock64` 1000×, then overlays the histograms
(`score_plots/minimize_report.html`).

**Result:** the distributions match — center *and* spread, including multi-modal
shapes. Mean |Δ of per-ligand means| across 24 ligands is **0.10 kcal/mol**
(median 0.08, max 0.33). A correctness gate confirms the `v = 0` objective
reproduces the binary's reported `Total` to < 0.01 kcal/mol, so any spread is the
minimizer, not the scorer.

Two test-harness subtleties are essential and easy to get wrong (both cost real
debugging time — see the repo memory note):

1. **`iseed` barely decorrelates across adjacent values.** `dockmin_sim.f` seeds
   the RNG as `default_seeds − iseed`, so `iseed 1, 2, 3` give *identical*
   minimizations, and a naïve `iseed 1..1000` sweep collapses to a handful of
   distinct results (looks artificially deterministic). The harness uses
   **widely-spaced iseeds** (stride 104729) for genuinely independent
   reminimizations.
2. **A `db2` packs several protomer/conformer hierarchies**, docked separately, so
   a `setnum` is *not* unique (e.g. L87762 has setnum 288 at both matchnum 761 and
   770 — two different orientations, one ≈ −9, the other ≈ −21). The harness
   identifies the exact start pose by **(setnum, matchnum)** and keeps
   `number_save 100` so it survives to OUTDOCK.

The pre-supplied `test_cases/minimize/*_ensemble.mol2` files came from a *modified*
binary (save-slots-as-restarts) and are a wider, non-standard reference; the fresh
`dock64` re-run above is the correct comparison.

## Gotchas

- **Angles are degrees; steps are 5° / 0.2 Å.** Convert with π/180 inside the Euler
  matrix.
- **`_BIG_ENERGY` is finite (1e30), not `inf`** — the simplex centroid averages the
  non-worst vertices, and `inf − inf` would NaN.
- **Rigid body only.** Every conf of the set gets the same `rotation`/`rec_center`; internal
  torsions are not optimized (strain is constant, excluded from `Total`).
- **Minimization-on is the pyDOCK default**, but the sampling test INDOCK sets
  `minimize no` explicitly, so `dock_b100_test.py` is unaffected. Constructing a
  bare `DockParams()` *does* enable it.
- **Distribution, not pose, is the fidelity metric.** Don't expect a given seed to
  match the binary; expect the histograms to.

## Source map

| file | role |
| ---- | ---- |
| `pyDOCK/sampling/minimize.py` | `minimize` public wrapper |
| `pyDOCK/sampling/_kernels.py` | `_euler_zxz`, `_sim_energy`, `_minimize_pose_kernel` |
| `pyDOCK/sampling/dock.py` | `DockedPose` transform fields; `dock_ligand` minimize + re-rank |
| `pyDOCK/sampling/params.py` | INDOCK minimization keys + `DockParams` defaults |
| `test_cases/minimize/minimize_recap.py` | pyDOCK-vs-`dock64` distribution harness |
| `dock3/src/dockmin_sim.f` | restart loop + initial-simplex + RNG seeding |
| `dock3/src/sim_simplex.f` | Nelder–Mead reflect/expand/contract/shrink |
| `dock3/src/euler2rot.f`, `transfm_conf.f`, `rigid_min.f` | transform + objective |
| `dock3/src/setdef.f`, `dokw.f` | defaults + INDOCK parsing |
| `minimize/README.md` | from-scratch theory/algorithm/RNG guide |

Primary references: Nelder & Mead 1965, *Computer Journal* 7:308; Press et al.,
*Numerical Recipes* (simplex). Original DOCK implementation: D.M. Lorber &
B.K. Shoichet 2001 (header in `dockmin_sim.f`), adapted from J.M. Blaney's RGDMIN.
