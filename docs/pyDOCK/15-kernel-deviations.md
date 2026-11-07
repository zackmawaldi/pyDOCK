# 15 — Deviations from DOCK 3.8

pyDOCK reproduces `dock64`'s numbers; it does **not** execute DOCK 3.8's
algorithms line for line. This doc is the ledger of every place the shipped
kernels depart from the Fortran — what changed, why, what it is worth, and
exactly what fidelity it costs. It is the doc to read before touching
`_kernels.py`, and the doc to update when you add a deviation of your own.

SymDOCK's deviations have their own ledger, in
[`17`](17-symdock.md#deviations) — the f32/f64 gap in the ligand-ligand term,
the per-row split that lets its N^2 loop vectorize, and `symmetry_fail`
over-reporting. Nothing there touches the plain DOCK 3.8 path: without an
affine operator every symmetry argument is ignored and the arithmetic is
unchanged.

[`11`](11-numba-acceleration.md) and [`12`](12-speed-benchmark.md) cover the
first acceleration round (the `@njit` port, `sphmatches` right-sizing, the O(1)
dedup). This doc covers **everything on top of that**, and corrects several of
12's conclusions that stopped being true once the bottleneck moved — see
"Where 11/12 went stale".

Headline, over the 702 full `xreal_*` ligands (the representative workload, not
the B100 building block):

| | main | shipped | vs dock64 |
| --- | ---: | ---: | ---: |
| matching | 19.39 ms | **4.99 ms** (4.00×) | — |
| scoring | 207.09 ms | **73.52 ms** (2.78×) | — |
| minimization | 2.49 ms | **1.47 ms** (1.74×) | — |
| **search** | 225.67 ms | **77.32 ms** (2.97×) | **0.56× → 1.73×** |

pyDOCK was 1.8× slower than the Fortran and is now 1.73× faster. `matched` and
`nscored` are **identical to main on all 702 entries** — the speed cost no
counters.

## Fidelity classes

Every row in the ledger is one of three things. Know which you are touching.

- **Exact** — provably identical output, argued from the code, and verified
  bitwise against the previous commit (B100 totals + pose order identical;
  `matched`/`nscored`/best-pose totals bit-identical over 108–702 entries).
  Most deviations are here.
- **Reassociated** — the same arithmetic in a different association order. Real
  but tiny: **1.4e-11** worst case on a B100 Total, pose order unchanged, no
  counter moved. These are the only reason the stack is not bit-identical to
  main.
- **Opt-in** — changes results; off by default. Exactly one: `orient_kabsch`.

The counts (`matched` 1010 / `nscored` 7268 / `saved` 73 on B100) are the
contract. Every deviation below preserves them, and
[`10-sampling-verification.md`](10-sampling-verification.md) is how you re-check.

## The ledger

| # | Deviation | Fortran it departs from | Class | Worth |
|---|---|---|---|---|
| 1 | DFS clique enumeration | `combinematches.f` + `otherdistcheck.f` | exact | **4.0× matcher** |
| 2 | Drop the per-seed `sphmatches` clear | `sphsfromdists.f:40-43` | exact | (part of 1) |
| 3 | Defer phi/solv until a set needs them | `score_conf.f` / `score_sets.f` | exact | **1.90× scoring** |
| 4 | Inline stage A into the orientation loop | — (codegen) | exact | 1.09× scoring |
| 5 | Interleave the vdW A/B tables | `chemscore.f` (data layout) | exact | 1.04× scoring |
| 6 | Clamp `xn`, not `(n, f)` | `chemscore.f` clamp ladder | exact | (part of 7) |
| 7 | Fold the grid affines | `phiscore.f`, `chemscore.f` | reassoc | 1.11× scoring |
| 8 | `floor()` → `int()` | `phiscore.f`, `solvation_score.f` | exact* | (part of 7) |
| 9 | Position-aligned scoring tables | `chemscore.f` per-atom lookups | exact | (round A) |
| 10 | Scratch buffers instead of per-call allocs | `orient.f`, `set_rotation.f` | exact | ~2% refiner |
| 11 | phi precomp C-contiguous at load | — (codegen) | exact | see *stale* §, below |
| 12 | Hoisted trilinear fraction products | `phiscore.f` etc. | reassoc | ~5 mul/eval |
| 13 | Scoped `fastmath` on scoring/minimizer | — (IEEE) | reassoc | 1.05× scoring |
| 14 | `nmatch < orient_buffer_size` gate | `degeneracycheck.f` | **bug fix** | correctness |
| 15 | `orient_kabsch` | `orient.f` (Hermans–Ferro) | **opt-in** | 0.7% e2e |

\* exact *given the scoring box* — see #8.

---

## Matcher

### 1. Depth-first clique enumeration (exact, 4.0×)

`combinematches.f` enumerates cliques with an **odometer**: a `places[]` counter
walks every `maxnodes`-subset of the seed's distance-compatible adjacency list,
and each complete candidate is handed to `otherdistcheck.f`, which re-checks all
pairwise distances from scratch. For B100 that is ~1.19 M candidates per dock,
nearly all rejected.

pyDOCK walks the same tree **depth-first, pruning incrementally**: at depth `d`
it tests only the new node against the `d-1` already-placed ones, so a prefix
that fails is abandoned before its whole subtree is enumerated.
`otherdistcheck.f` disappears — the function is gone, its work folded into the
walk.

This is exact, and `_combine_matches`' docstring carries the four-part argument:

1. the room bound `places[depth] > matchcount - (maxnodes - depth)` reproduces
   `process_this`, *including* its `matchcount < maxnodes` quirk;
2. the incremental check reproduces `_other_dist_check(depth)` by induction —
   every pair the full check would test has already been tested at some depth;
3. first-encounter order is preserved, which matters because the dedup
   (`degeneracycheck.f`) and the top-N save are order-sensitive;
4. a pruned prefix could never have reached the dedup table or the store anyway.

Verified by a property test over 222 random configurations × all nine
`(minnodes, maxnodes, match_method)` combinations: 16624 emitted cliques,
0 divergences from the odometer.

### 2. Dropping the per-seed `sphmatches` clear (exact)

`sphsfromdists.f:40-43` clears the whole scratch array every seed (its own
comment: `!clear the whole array`). Doc 12 right-sized it; the DFS lets us delete
it. The odometer navigated the array by **zero sentinels**, so it genuinely
needed the fill. The DFS bounds every probe by `matchcount` and can never read a
stale row. Rows above `matchcount` now hold garbage from earlier seeds by design
— `_sphs_from_dists`' docstring says so explicitly, so nobody reintroduces an
index-by-sentinel scan.

### 14. The `nmatch < orient_buffer_size` gate (bug fix)

A latent infinite loop, inherited in spirit from `degeneracycheck.f`. The dedup
is an open-addressing hash table sized 16384 for `orient_buffer_size = 6000`. It inserted a key
per unique clique **unconditionally**, while `_set_rotation` silently dropped
cliques once `nmatch` hit `orient_buffer_size`. Nothing bounded insertions by `orient_buffer_size`, so a
pathological ligand could fill the table past capacity and the probe loop — which
terminates only on an empty slot or a match — would spin forever. Gating
insertion on `nmatch < orient_buffer_size` closes it. Unreachable at the production config; it
would have been a hang, not a wrong answer.

### 15. `orient_kabsch` (opt-in, off by default)

`orient.f` solves the clique rotation with **Hermans–Ferro** iterative plane
rotations, stopping at `tol = 1e-3` after at most 100 sweeps.
`_kernels._orient_kabsch` solves the same orthogonal-Procrustes problem
*exactly*, via a closed-form 3×3 SVD (Cardano's formula on `HᵀH`). Enable with
`DockParams.orient_kabsch` or INDOCK `orient_kabsch yes`.

It is **2.33× faster** (685 → 294 ns/call) and strictly the better fit — lower
residual on 2192/2192 real cliques, never worse. It is off anyway, for two
measured reasons:

- **It is not dock64.** Over 702 entries, `nscored` agreement with the binary
  collapses from **0.937 → 0.125**. On B100: `nscored` 7268 → 7240, `saved`
  73 → 88.
- **It buys nothing.** `_orient` is ~5% of the matcher and the matcher ~4% of
  search, so 2.33× on the solve is **0.7% end-to-end** — inside the noise floor
  (2.94× vs 2.92× against main).

And the better fit does **not** dock better: across 108 entries the best-pose
Total is a coin flip (better on 46.2%, worse on 53.8%, median +0.026 kcal/mol).
Fitting the matching-sphere clique more tightly is simply not the docking
objective — the spheres are a proxy for the site, and Hermans–Ferro's residual
slack is not an error the score cares about.

Two things to know if you touch it (both cost real debugging):

- the cliques are **coplanar at n = 3** (three points and their centroid span a
  plane), so `H` is rank-deficient, `s₃ = 0`, and `u₃` must come from `u₁ × u₂` —
  never `H v₃ / s₃`;
- with `v₃ = v₁ × v₂` and `u₃ = u₁ × u₂`, `det(V) = det(U) = +1` by construction,
  so `R = V Uᵀ` already has `det = +1` and **no explicit Kabsch d-correction is
  wanted — adding one produces reflections**. The two sign cases fold into the
  same expression, giving `tr(RH) = s₁+s₂±s₃`, the correct constrained optimum
  either way.

`orient_kabsch` is a **pyDOCK extension, not a DOCK 3.8 keyword** — `dokw.f` has
no such word, so `dock64` warns and skips it in a shared INDOCK.

---

## Scoring

### 3. Deferring phi/solv until a surviving set needs them (exact, 1.90×)

The largest scoring win, and it is free.

`score_conf.f` scores a conformer in three passes: transform + box gate, vdW,
then phi + solv — the last skipped when vdW bumps (`score_conf.f:76`). But
phi/solv results are only ever *read* when assembling a **set** whose conformers
are all `_OK` (`score_sets.f:279-392`). On real ligands only **~0.6%** of the
conformers that reach pass 3 are in any such set; the other 99.4% had their
electrostatics and desolvation computed and thrown away.

So the kernel splits at the vdW/phi line — `_stage_a_conf` (transform + gate +
vdW) and `_stage_b_conf` (phi + solv) — and `_dock_orient_loop` walks the set
table **first** to mark which conformers a surviving set actually needs.

- **`numscored` is untouched**: it counts conformers that clear the box gate,
  which is a stage-A verdict.
- Both stages **recompute the transform inline** rather than sharing a buffer of
  transformed coordinates. Stage A is hot and now stores nothing; stage B is rare
  enough that redoing 9 flops/atom beats storing 3 floats/atom for every atom
  stage A touches. This retired the `tco` scratch and `maxconfatoms` entirely.
- `_sim_energy` gets the same treatment, so a trial pose the simplex throws into
  a bump costs no phi/solv at all.

`_score_conf_kernel` survives as the eager both-stages composition — the readable
reference and the scoring-parity harness's entry point.

> The report that proposed this expected the win because pass 3 is "~⅔ of the
> lookup work". It isn't: the vdW-first short-circuit already retires most
> conformers, so pass 3 is only ~18% of stage A's atom visits. The win is real
> but comes from *which* conformers, not how many.

### 5. Interleaving the vdW A/B tables (exact, 1.04×)

`chemscore.f` reads the A and B interpolants at the **same** cell index, but they
were two separate `(ngrd, 8)` arrays — ~212 MB each for a real grid, walked in
random order. Every scored atom took two cache misses into two distant regions
and burned two TLB entries. One `(ngrd, 16)` table puts a cell's 16 coefficients
in 128 contiguous bytes: one TLB entry, second line adjacent rather than a page
away. `VdwGrid.a_precomp`/`.b_precomp` remain as strided **views** so the NumPy
reference scorer and the docs still address A and B separately without
duplicating 424 MB.

### 6. Clamping `xn`, not `(n, f)` (exact)

`chemscore.f` clamps with four branches per axis:

```
n = floor(xn); f = xn - n
if n < 0:       n = 0;      f = 0.0
elif n > gp-2:  n = gp-2;   f = 0.999999     # <-- also pins f
if f < 0.0:       f = 0.0                    # dead: floor => f in [0,1)
elif f > 0.999999: f = 0.999999              # xn just below an integer
```

pyDOCK clamps `xn` itself instead — `xn = min(max(xn, 0), (gp-2)+0.999999)`, then
`n = int(xn)`, `f = min(xn-n, 0.999999)`. Twelve branches become three min+max
pairs, and it reproduces the ladder **exactly**: `xn < 0` → `(0, 0)`; `xn ≥ gp-1`
→ `(gp-2, 0.999999)`; anything between is untouched and only the fraction cap can
fire.

> **The trap:** clamping `n` alone is *not* equivalent, because the `n > gp-2` arm
> also pins `f` to the cell's far face. For `xn = 5.3, gp-2 = 4` the original
> evaluates at grid coord ≈5.0; clamping `n` alone gives 4.3 — a different point
> in space, not a rounding difference. This is why the clamp is on `xn`.

`build_score_tables` asserts `int(vdw_xn_max) == grdpts-2` rather than trusting that
`0.999999` stays representable next to `grdpts-1`; a grid large enough to round it
to `1.0` would index one cell out of bounds and read silently.

### 8. `floor()` → `int()` (exact, given the box)

Truncation differs from floor only for negative inputs, and `grid_limits`
guarantees non-negative ones: `phi_min/phi_max` pin phi's `xn` to `[1, nsize-1]`,
`sol_min/sol_max` pin solv's `sl` to `[0, scadif]`. For `_solv_at` truncation is
also the *safer* boundary behaviour — an `sl` rounding a hair below zero gives
`(0, -tiny)`, where floor gives `n = -1` and indexes the grid from the far end.

### 9. Position-aligned scoring tables (exact)

`chemscore.f`'s inner loop walks `coord_atom[a] → vdwtype[g] → sra[t]`: three
dependent loads per operand, per atom, per conformer, per orientation — all
loop-invariant across orientations. `_tables.ScoreTables` hoists every one into a
flat array indexed by *coordinate position*, built once per (ligand, grids). The
unary minus on the desolvation weights is folded in too (IEEE negation is an exact
sign flip), and `solvation_score.f`'s H-grid test becomes a precomputed
per-coordinate bool, dropping `has_hydrogen` out of every kernel signature.

### 4. Inlining stage A (exact, 1.09×)

`_stage_a_conf` runs once per conformer from a loop that reuses the same
rot/coml/comr/box, but as a separate `@njit` call it re-loaded those ~20 scalars
every conformer. `inline="always"` lets LLVM hoist them out of the loop.

Stage B is deliberately **not** inlined: it is called from a branch inside the
same loop, and inlining it there bloats the loop enough to cost ~4% of scoring.
It buys ~8% on the refiner, but scoring outweighs the refiner ~70×.

### 10. Scratch buffers instead of per-call allocations (exact)

`orient.f`/`set_rotation.f` build their workspace fresh each call; the port did
too (`np.zeros`, `np.eye`). **Every `np.empty`/`np.zeros` inside an `@njit`
function is a heap allocation** — cheap once, not cheap once per clique or per
simplex evaluation. `_run_matching_kernel` and `_minimize_pose_kernel` now own the
buffers and thread them down. Worth ~2% on the refiner (where the allocations
actually were — `_sim_energy` runs per simplex step, not per dock); doc 12
measured it at ~0 ms on B100 and was right *for B100*.

The same rule bit again later: `_orient_kabsch` written with `np.empty` locals ran
at 458 ns/call, and rewriting it scalar-only took it to **294 ns**. If a small
njit function is slower than it looks, check for allocations first.

Only the buffers `_set_rotation` fully overwrites need no zeroing — and note it
writes only rows `0..wrtnod-1` of `matched_lig_out`/`matched_rec_out`, so with
`nodes_minimum 3, nodes_maximum 4` a size-3 clique leaves row 3 uninitialized.
Those rows reach `DockedPose.matched_rec_spheres/matched_lig_spheres` and the mol2 OXR/OXS lines. **Pre-existing,
unreachable at the production config** (`minnodes == maxnodes == 4`), and left
alone — but it is a real latent bug if anyone sets `nodes_minimum 3`.

### 11. phi precomp C-contiguous at load (exact)

`read_phi` reshapes with `order="F"` (DelPhi is column-major) and `np.stack`
inherits its inputs' stride order, so the phi precomp cube arrived **neither C nor
F**. Numba specializes on layout: an `A`-layout signature lowers every coefficient
load in `_phi_at` to full stride arithmetic instead of base+constant offset.
`np.ascontiguousarray` at grid load fixes it. Values untouched.

This directly contradicts doc 12's "B — contiguous signatures" null result; see
"Where 11 and 12 went stale". The general lesson: **assert the layout, don't
assume it** — check `arr.flags.c_contiguous` on anything crossing into `@njit`.

---

## Numeric

These are the only reasons the stack is not bit-identical to main. Total measured
drift: **1.4e-11** on a B100 Total, pose order identical, no counter moved.

### 7. Folded grid affines (reassociated, 1.11× with #6)

`phiscore.f` computes `(p - oldmid)*phiscale + goff`; pyDOCK precomputes
`phi_affine = goff - oldmid*phiscale` and evaluates `p*phiscale + phi_affine` — one FMA per
axis. Same for `chemscore.f`'s `(p - offset)*invgrid`. Algebraically identical,
but it re-associates, so `xn` moves by ~1 ulp.

### 12. Hoisted trilinear fraction products (reassociated)

The leaves evaluated `coef * f0 * f1 * f2`, which Python left-associates as
`((coef*f0)*f1)*f2` — the coefficient multiplies *first*, so the eight terms share
no subexpression and the products cannot be hoisted for free. `_tri_weights`
pulls them out, re-associating to `coef * ((f0*f1)*f2)`: ~5 saved multiplies per
evaluation, ~1 ulp. **If the counts ever shift unexpectedly, revert here first.**

### 13. Scoped `fastmath` (reassociated, 1.05×)

`fastmath={contract, reassoc, nsz, arcp}` on the trilinear leaves, both conf
stages, the orientation loop, and the refiner. Grants FMA contraction and lets
LLVM re-tree the 8-term trilinear sums (dependency depth 7 → 3).

- **Not `nnan`/`ninf`**: `_sim_energy` traffics in the `1e30` `_BIG_ENERGY`
  sentinel and the simplex averages it, so LLVM must not assume finiteness.
- **Not on the matcher.** Its float32 distance compares fix the `matched` count —
  the tightest contract in the suite — and it is not arithmetic-bound anyway.

This supersedes 11's blanket "No `fastmath` anywhere" rule, which is now scoped
rather than absolute. It is worth 1.05×, not the 1.15–1.4× predicted: the scoring
kernel is bound by the random walk over the 424 MB vdW table, so shortening its
arithmetic dependency chains recovers little.

---

## Tried, measured, reverted

Recorded so nobody re-derives them. Full data:
`kernel_optimization/RESULTS.md`.

### float32 grids — **11% slower**

The premise is false. The argument is that float32 "halves every cache line's
payload — an 8-coefficient cell row becomes 32 bytes, one line instead of two".
At float64 a row is 8 × 8 = **exactly 64 bytes = exactly one cache line already**,
so float32 halves the *footprint* without reducing lines touched per lookup. With
a 16 MB L3 against a 424 MB table the random walk misses either way, so there was
no bandwidth win to collect — only 16 extra float32→float64 conversions per
lookup. 130.3 → 144.5 ms. The layout win was #5 instead.

### Bounding-sphere box gate — wrong granularity, then not worth it

Removing the per-atom box test entirely is worth 1.235×, so a gate that proves a
conformer inside the box (making the test dead) looks attractive. Both forms lose:

- **Per conformer: 7% slower.** The proposal assumes "≤30 verts per variant". Real
  db2 conformers average **3.56 atoms** (median 3; 84.6% have ≤4), so a gate
  costing ~9 flops + 12 compares cannot amortise against the ~21 per-atom compares
  it removes.
- **Per orientation (one whole-ligand sphere): 1.00×.** Amortises fine, but only
  fires on 24.3% of orientations — a ligand's radius is ~11.6 Å in a ~27×28×32 Å
  box, so it barely fits — and the measured result was dead even.

Both are *exact* (a rigid transform preserves `|x_a − cen|`), so this is purely a
performance verdict; revisit if conformers ever get large.

## Where 11 and 12 went stale

Read those docs with this section next to them.

- **11 "No `fastmath` anywhere"** → now scoped (#13). The rule survives for the
  matcher, which is what it was really protecting.
- **12 "float32 grids — no gain here… could matter for much larger ligands"** →
  re-measured on a workload whose grids *do* spill cache, and it is **11% slower**,
  for a structural reason (the cache-line argument above), not a workload one.
- **12 "B (contiguous signatures): numba already specializes… there is no separate
  gain"** → **false**. `read_phi` fed `build_precomp_cube` an `order="F"` grid and
  `np.stack` inherited its stride order, so the phi precomp arrived neither C nor
  F and Numba typed `_phi_at`'s `precomp` as `A`-layout — every coefficient load
  lowered to full stride arithmetic. Fixed at grid load (#11).
- **12 "scratch buffers — negligible (~0 ms)"** → true on B100; ~2% on the
  refiner, which is where the allocations actually were.
- **11/12 "Ideas to go further #1: prune the enumeration"** → done (#1), 4.0×.
- **11/12 "#3: drop the dead `matched_lig_out`/`matched_rec_out` stores"** → **do not.** They are
  no longer dead: the mol2 writer emits them as the OXR/OXS lines
  ([`13`](13-mol2-writer.md)).
- **11/12 "#5: revisit float32 for large ligands"** → done, and it loses.
- **11's timing table (38.3 ms B100)** → now 12.5 ms; and B100 is the wrong
  yardstick anyway (see below).

## A note on benchmarking this code

- **Benchmark the `xreal_*` full ligands, not B100.** B100 is a 25-atom building
  block whose grid working-set is cache-resident; the production workload is
  ~20–30 heavy atoms with hundreds-to-thousands of conformers hammering a 424 MB
  vdW table. Several of 12's conclusions are artifacts of the small case. B100
  remains the right *correctness* case (it is the 1010/7268/73 contract).
- **The noise floor is ~1.6%** on a summed metric and ~3.8% on a median (same
  build, back-to-back, idle box, 424 MB working set). Anything under ~1.05× needs
  repeats before you believe it.
- **A/B against a git worktree of `main`**, not against remembered numbers, and
  pair entries **positionally** — the sweep contains the same ligand at several
  protonation states, so keying by name silently collapses them and compares
  mismatched rows.

## Pointers

- Kernels: `pyDOCK/sampling/_kernels.py`. Tables: `pyDOCK/sampling/_tables.py`.
  Grid layout: `pyDOCK/grids/vdw.py`, `pyDOCK/_precomp.py`.
- Measured data, per change, with the reverted ones:
  `kernel_optimization/RESULTS.md`.
- Benchmarks: `test_cases/timing_bench/run_bench.py` (`--kabsch`),
  `compare_builds.py` (build-vs-build + figures), `bench_b100.py`,
  `kernel_optimization/bench_orient.py` (rotation solves).
- Rotation-solve variants incl. the LAPACK reference:
  `kernel_optimization/orient_variants.py`.
- DOCK 3.8: `dock3/src/combinematches.f`, `otherdistcheck.f`, `sphsfromdists.f`,
  `degeneracycheck.f`, `orient.f`, `score_conf.f`, `score_sets.f`, `chemscore.f`,
  `phiscore.f`, `solvation_score.f`, `dokw.f`.
- Prior rounds: [`11`](11-numba-acceleration.md), [`12`](12-speed-benchmark.md).
  Matcher semantics: [`09`](09-sampling-matching.md). Verification:
  [`10`](10-sampling-verification.md).
