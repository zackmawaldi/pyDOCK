# 12 — speed-fix benchmark

> **Superseded in part by [`15-kernel-deviations.md`](15-kernel-deviations.md).**
> Every measurement here is on **B100**, a 25-atom building block whose grid
> working-set is cache-resident. That turned out to be the wrong yardstick: on the
> production workload (the `xreal_*` full ligands, hundreds-to-thousands of
> conformers against a 424 MB vdW table) several of the null results below are not
> null, and one — "B is a no-op" — is simply wrong. Each is flagged **[stale]**
> inline; `15` has the corrected data. The `sphm` and `dedup` findings still hold.

This doc is the empirical companion to [`11-numba-acceleration.md`](11-numba-acceleration.md):
it benchmarks each candidate matcher/scoring optimization for the B100 docking
pipeline, individually and combined, against exact correctness, and records which
ones shipped. Read `11` first for how the Numba kernels are built and how they
were profiled; this doc is the A/B data those decisions rest on.

Goal context: the Fortran `dock64` binary docks B100 (match + score) in
**~0.05 s (50 ms)** (`test_cases/docked/bbs/xreal_0_BBs_outdocks/B100_OUTDOCK.0`);
the first Numba build sat right at that, and the shipped optimizations put pyDOCK
below it.

## TL;DR — recommendation

**Implement `sphm` + `dedup`. Skip the rest.**

- `sphm` (right-size the `sphmatches` scratch): **−25%** (51 → 38 ms), *one line*, zero risk.
- `dedup` (O(1) hash-set degeneracy check): **−7%** (additional), ~30 contained lines, provably exact.
- Together: **51 → 35 ms (−32%)**, which *beats* dock64's ~50 ms, with `1010/7268/73` and every score bit-identical.
- `error_model="numpy"`, scratch buffers, float32 grids, and `fastmath` each buy **~0 ms** here — no measurable gain, so not worth the churn (and float32/fastmath carry latent correctness risk for zero upside).
  - **[stale]** On the full `xreal_*` ligands: scratch buffers ship (~2% on the refiner), scoped `fastmath` ships (1.05× scoring), and float32 grids are **11% slower**, not neutral. See [`15`](15-kernel-deviations.md).

## Method

- Parameterized copy of the sampling kernels (`_exp_kernels.py`) with env-var
  toggles, each variant compiled fresh in its own subprocess (`cache=False`, so
  variants can't cross-contaminate). Baseline (all toggles off) reproduces the
  shipped kernel exactly.
- Timing: best-of-9 warm calls, matcher (`run_matching`) and full `dock_ligand`
  measured separately; `scoring = full − matcher`. Single B100 ligand on
  `epyc-a40`. Run-to-run noise ≈ ±0.5 ms (visible in the null results below).
- Correctness gate every run: `matched==1010`, `nscored==7268`, `saved==73`,
  0 `(set,match)` mismatches, max score error vs `dock64` OUTDOCK, max coord
  error vs `poses.mol2`. **All 9 configs PASS with identical error (0.0356 score,
  0.0001 Å coord).**

## Results

Full `dock_ligand` time, ms (lower better); Δ vs baseline:

| Config | matcher | scoring | full | Δ full | correctness |
|---|---:|---:|---:|---:|---|
| baseline | 44.4 | 6.7 | 51.1 | — | PASS |
| **sphm** | 32.2 | 6.3 | **38.4** | **−12.6 (−24.7%)** | PASS (identical) |
| **dedup** (O(1)) | 40.7 | 6.8 | **47.5** | **−3.6 (−7.0%)** | PASS (identical) |
| AB — `error_model="numpy"` | 44.3 | 6.5 | 50.8 | −0.3 (−0.6%) | PASS |
| C — scratch buffers | 44.3 | 6.9 | 51.2 | +0.1 (noise) | PASS |
| F — float32 grids | 44.8 | 6.3 | 51.1 | 0.0 (noise) | PASS |
| fastmath | 44.7 | 6.2 | 50.9 | −0.2 (noise) | PASS |
| **combo: sphm+dedup+scratch+err** | 28.2 | 6.7 | **34.9** | **−16.2 (−31.7%)** | PASS (identical) |
| combo: all (+f32+fastmath) | 28.2 | 6.2 | 34.4 | −16.7 (−32.7%) | PASS |

`sphm` (−12.6) and `dedup` (−3.6) sum to −16.2, exactly the combo delta →
independent and additive. Everything past sphm+dedup is within noise.

## Per-fix analysis

### `sphmatches.fill(0)` right-sizing — **the win (−25%)**
`_sphs_from_dists` begins each seed with `sphmatches.fill(0)`, and the array was
sized `(_SPHM+1, 3) = (5001, 3)` — **15,003 elements zeroed per seed × 1694 seeds
≈ 200 MB of pointless memset per dock**, to reset an array that never uses more
than `1+(L-1)*(R-1) = 181` rows. Sizing it to `(L*R+2, 3)` (= 211 for B100)
keeps the fill but makes it ~24× smaller. Profiling had pinned this precisely:
`_sphs_from_dists` was 7722 ns/call of which 7646 ns (99%) was the fill.
One line, no algorithm change, exact.

**DOCK 3.8 has this bug too.** pyDOCK's `.fill(0)` was a faithful port of
`sphsfromdists.f:40-43`, which zeroes the whole `(maxpts*maxpts/2)+1` array every
seed — its own comment literally reads `!clear the whole array`. With
`MAXPTS = 100` (`dock3/src/spheres.f:6`) that is `(5001, 2)` = ~10 k int writes ×
~1694 seeds ≈ 17 M writes/dock, a few ms even in optimized Fortran (the loop
vectorizes to a memset, but is still O(array size), not O(matchcount)). So
right-sizing the clear to the actual `maxlig*maxrec` bound is a genuine
improvement DOCK 3.8 itself could adopt, not merely a Python-port artifact fix.

### O(1) degeneracy dedup — **worth it (−7%)**
The original `_degeneracy_check` linearly scans all prior node-hashes — O(hashcount)
per candidate, hashcount → 1010, so ~O(n²). Replacing it with an open-addressing
`int64` hash set keyed on the **sorted** 4 node-hashes (a canonical, order-
independent key) is O(1) and reproduces the *exact* same accept/reject decisions
(verified: identical `1010/7268/73` and bit-identical scores). Measured −3.6 ms
(more than the ~2 ms the profile estimated — the A/B also removes the `tmphash`
reset and `hash_arr` writes). ~30 well-contained lines. The one "complex but
justified" change.

### `error_model="numpy"` (A) — negligible
Drops the per-division zero-check. We have almost no divisions in the hot path
(reciprocals are premultiplied), so −0.3 ms. Harmless, but not worth a separate
flag. **Note on B (contiguous signatures):** numba already specializes on the
actual array layout, and we pass C-contiguous arrays everywhere, so C-contiguous
codegen is *already in effect* — there is no separate "B" gain to capture.

> **[stale — B is wrong.]** We did *not* pass C-contiguous arrays everywhere.
> `read_phi` reshapes with `order="F"` and `np.stack` inherits its inputs' stride
> order, so the phi precomp arrived neither C nor F, and Numba typed `_phi_at`'s
> `precomp` as `A`-layout — every coefficient load lowered to full stride
> arithmetic instead of base+offset. Fixed at grid load
> (`np.ascontiguousarray` in `read_phi`). The lesson: assert the layout, don't
> assume it — check `arr.flags.c_contiguous` on anything crossing into `@njit`.

### Scratch buffers (C) — negligible
Reusing preallocated buffers in `_orient`/`_set_rotation` instead of per-call
`np.zeros`/`np.eye` saved nothing (~0 ms). `_orient` is only ~0.9 ms total and
numba already lowers those tiny fixed-size allocations efficiently. Not worth the
extra threaded arguments.

> **[stale]** Shipped anyway: ~2% on the *refiner*, which is where the
> allocations actually hurt (`_sim_energy` runs them per simplex evaluation, not
> per dock). Numba heap-allocates every `np.empty` inside jitted code — worth
> remembering generally: rewriting `_orient_kabsch` from `np.empty` locals to
> scalars took it 458 → 294 ns/call.

### float32 grids (F) — no gain here
Halving grid-coefficient memory gave **0 ms** — for a 25-atom ligand the touched
grid cells are cache-resident, so scoring is not bandwidth-bound. Correctness was
unaffected (score error stayed 0.0356). Could matter for much larger ligands /
many-atom conformers, but adds a precision risk that must be re-verified per
workload. No reason to adopt now.

> **[stale — the "could matter for larger ligands" hedge is wrong.]** Measured on
> a workload whose grids *do* spill cache (424 MB vdW table, 16 MB L3): **11%
> slower** (130.3 → 144.5 ms). The reason is structural, not workload-dependent —
> at float64 an 8-coefficient row is 8 × 8 = **exactly 64 bytes = exactly one
> cache line already**, so float32 halves the footprint without reducing lines
> touched per lookup, and the random walk misses either way. All it adds is 16
> float32→float64 conversions per lookup. The real layout win was interleaving the
> A/B tables ([`15`](15-kernel-deviations.md) #5).

### fastmath — no gain, real risk
**0 ms.** The scoring polynomials are already well-scheduled; relaxed IEEE bought
nothing. It *happened* to preserve the counts here, but it reorders FP sums and
could flip a save-tie on another ligand — pure downside for zero upside. Skip.

> **[stale]** A **scoped** subset (`{contract, reassoc, nsz, arcp}` — not
> `nnan`/`ninf`, which would break `_sim_energy`'s `1e30` sentinel) is worth 1.05×
> on the full ligands and ships on the scoring/minimizer path only. Drift is
> 8.7e-12 on a B100 Total with the counts intact. The matcher stays exact — the
> tie-risk this section worries about is real *there*, which is where the rule now
> lives. See [`15`](15-kernel-deviations.md) #13.

## Final recommendation

Implement **`sphm` + `dedup`** in the shipped kernels:

- **`sphm`** — change the `sphmatches` allocation in `_run_matching_kernel` to
  `np.zeros((L*R + 2, 3), ...)`. Mandatory: 25% for one line, no risk.
- **`dedup`** — add `_node_key` + `_dedup_probe_insert`, swap the linear scan in
  `_degeneracy_check` for the hash set, thread the table through
  `_combine_matches`/`_run_matching_kernel`. A clean 7% with exact behavior.

**Verified on the shipped code** (`bench_b100.py` after applying sphm+dedup to
`pyDOCK/sampling/_kernels.py`): matcher **44 → 28.7 ms**, full dock **50.7 →
38.3 ms** (−25%), ~305× over the 11.67 s pure-Python baseline and ~23% under
dock64's 50 ms — with `1010/7268/73` and every score bit-identical (0.0356 /
0.0001 Å). (The controlled matrix predicted ~35 ms; the extra ~3 ms is
scoring-split measurement noise on this shared node — the matcher, the part the
fixes touch, matches the matrix's 28 ms exactly.)

Do **not** adopt `error_model`/scratch/float32/fastmath: no measurable benefit,
and the last two trade a correctness risk for nothing.

## New ideas to go further

After sphm+dedup the matcher is ~28 ms, now dominated by the **clique enumeration
itself**: `_combine_matches`' `places[]` walk (~18 ms) + 1.19 M `_other_dist_check`
calls (~6 ms). Scoring is ~6–7 ms (mostly the 30 k vdW evals). Ideas, roughly by
value:

> **[stale — 1, 3 and 5 are resolved; see [`15`](15-kernel-deviations.md).]**
> 1 shipped (depth-first enumeration, 4.0× on the matcher). 3 must **not** be
> done — `xos/xor` now feed the mol2 OXR/OXS lines. 5 was measured and loses.

1. **Prune the enumeration (attack the ~24 ms core).** The walk enumerates every
   4-subset of the seed's distance-compatible adjacency list and rejects most via
   `_other_dist_check`. Building a *pairwise-compatibility graph* over the
   adjacency entries once per seed and enumerating only cliques within it would
   cut the 1.19 M candidates dramatically. This is algorithmic and must be proven
   to preserve the exact 1010 (enumeration order + dedup), so it needs the same
   A/B rigor — but it's the only lever with double-digit-ms headroom left.
2. **Multi-ligand parallelism (the real production win).** `nogil=True` + a thread
   pool over a ligand batch — ligands are independent, no shared state, counts
   untouched. Doesn't help one B100's latency, but linearly scales a screen of
   millions. Highest throughput ROI by far.
3. **Drop unused `matched_lig_out`/`matched_rec_out` stores.** `_set_rotation` writes the matched
   clique coords (24 floats × 1010 orientations), but `dock_ligand` only consumes
   `coml/comr/rot` — the `xos/xor` outputs are dead for docking. Removing the
   stores (or making them opt-in) is a small, safe trim (~0.1–0.3 ms).
4. **Trim per-dock Python glue.** py-spy (native) showed real time in numpy C
   funcs (`ascontiguousarray` copies, fancy-index in `_assemble_pose_xyz`,
   `DockedPose` construction). For B100 the 7 `ascontiguousarray` calls are
   mostly no-ops, but at batch scale collapsing the glue (build poses in bulk,
   skip redundant copies) shaves fixed overhead.
5. **Revisit float32 grids for large ligands only.** Neutral here, but for
   many-atom / many-conformer ligands where the grid working-set spills cache it
   could help scoring — gate it behind a per-run correctness re-check.

## Reproduce

The benchmark harness lives at the **repo root** (run from there):

```
sh _expmatrix.sh        # runs all 9 configs, prints the RESULT table
```
Harness: `_exp_kernels.py` (a parameterized copy of `pyDOCK/sampling/_kernels.py`
with env-toggled optimizations), `_exprun.py` (one config: time + correctness
vs OUTDOCK). Toggles: `EXP_SPHM/EXP_DEDUP/EXP_SCRATCH/EXP_ERR/EXP_FM/EXP_F32`.
Each config compiles fresh in its own subprocess (`cache=False`) so variants
can't cross-contaminate; the baseline (all off) reproduces the shipped kernel.
