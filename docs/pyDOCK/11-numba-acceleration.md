# 11 — Numba acceleration

> **Superseded in part by [`15-kernel-deviations.md`](15-kernel-deviations.md).**
> This doc describes the *first* acceleration round. A later round replaced the
> clique enumeration, made phi/solv lazy, and scoped `fastmath` on — which moved
> the numbers below and invalidated several conclusions here (flagged inline as
> **[stale]**). `15` has the current ledger and a "Where 11 and 12 went stale"
> section. Read this for how the kernels were built and profiled; read `15` for
> what they do now.

This doc covers the **Numba `@njit` build** that makes pyDOCK's docking fast
enough to match (and beat) the Fortran `dock64` binary. It sits on top of the
verified sampling stage (`09`) and scoring kernel (`02`/`03`): the *numbers* are
unchanged — B100 still reproduces `dock64` exactly — only the *speed* changed.
Read `09` first for what the matcher/driver do; this doc is how they were
compiled, profiled, and optimized. The empirical per-fix benchmark is the
companion [`12-speed-benchmark.md`](12-speed-benchmark.md).

Headline: one B100 dock went from **~11.7 s** (pure Python) → **50.7 ms** (naive
`@njit`) → **38.3 ms** (optimized), versus `dock64`'s ~50 ms — with `matched`
1010, `nscored` 7268, 73 saved poses, and every score bit-identical.

## What got compiled

All hot numerics live in one module, **`pyDOCK/sampling/_kernels.py`**, as
`@njit(cache=True)` scalar-loop functions that take raw NumPy arrays and scalars
— Numba cannot see the frozen dataclasses (`Ligand`, `Dockfiles`, `PhiGrid`, …),
so they must be unpacked first. The existing public entry points became **thin
Python wrappers** that unpack the dataclasses, call the kernel, and re-pack:

- `pyDOCK/sampling/dock.py:dock_ligand` — unpacks the grids/ligand, runs the
  matcher, then hands the whole orientation loop to `_dock_orient_loop`; rebuilds
  only the ≤`nsav` saved poses as `DockedPose` objects.
- `pyDOCK/sampling/match.py:run_matching` — unpacks `DockParams` to scalars,
  ensures float32 distances, calls `_run_matching_kernel`, re-wraps the dict.

**`pyDOCK/scoring.py` was deliberately not touched.** `score_pose`/`score_atoms`
stay pure-NumPy so the scoring POC harness (`dock_tests.py`) passes byte-for-byte
unchanged with zero risk (`08`). The sampling path gets its own fused scalar
scorer inside `_kernels.py` — a duplicate of the same math is simpler and safer
than forcing one kernel to serve both the vectorized POC and the fused per-conf
path. `scoring.py` remains the line-by-line reference for the per-grid formulas.

### The three kernel groups

1. **Fused per-conformer scorer** — `_kernels._score_conf_kernel`. *[stale]* —
   now split into `_stage_a_conf` / `_stage_b_conf` so phi/solv can be deferred
   until a surviving set needs them ([`15`](15-kernel-deviations.md) #3);
   `_score_conf_kernel` remains as the eager composition. One scalar
   loop over a conf's atoms that fuses what used to be four passes: apply the
   matching transform (`transfm_conf.f`), gate on the scoring box
   (`check_conf_og.f`), then score. It scores **vdW first** and, if
   `vdw > bump_maximum`, returns immediately without touching electrostatics or
   desolvation — the `score_conf.f:76` short-circuit. This is exact: a bumped
   conf invalidates every set that contains it, so its elec/polar_desolv/apolar_desolv are never
   consumed (`dock.py` set assembly). The profiler confirmed it works — for B100,
   30 k vdW evals but only ~13 k phi/solv evals (the short-circuit skipped ~57%).
2. **The matcher** — `_kernels._run_matching_kernel` plus the clique helpers
   (`_sphs_from_dists`, `_combine_matches`, `_other_dist_check`,
   `_degeneracy_check`, `_set_rotation`, `_orient`). A near-verbatim port of the
   1-based scalar loops from `match.py` (`09`), which were written numba-ready
   from the start. *[stale]* — `_combine_matches` is now a depth-first walk and
   `_other_dist_check` is gone, folded into it ([`15`](15-kernel-deviations.md) #1).
3. **The fused orientation loop** — `_kernels._dock_orient_loop`. The whole
   `dock_ligand` core (loop over orientations × confs × sets + the top-N insertion
   save with the strict-inequality tie rule) lifted into one compiled function
   over preallocated arrays. It returns the saved `(total, elec, vdw, polar_desolv,
   apolar_desolv, set, match)` arrays; Python rebuilds the poses. Keeping the save *in* the kernel is
   what preserves the exact 73 — enumeration order and the tie rule are reproduced
   by construction.

### Why scalar-in-njit beats vectorized NumPy

The pure-Python/NumPy scorer called `score_atoms` **7268 times** per dock, each
on a **1–10-atom** array. At that size the work is dwarfed by per-call Python
dispatch and the ~15 temporary allocations each vectorized helper makes. The
compiled kernel is a tight scalar loop with **zero temporaries** — this is where
the scoring path's ~1000× speedup comes from, not from smarter math.

## Fidelity constraints (do not break these)

The counts are integer-exact and must stay that way. When touching `_kernels.py`:

- **Distances are float32.** `internal_distances` (`match.py`) stays pure NumPy
  and emits float32; the kernel receives float32 `disl/disr` and a float32
  tolerance, and uses the builtin `abs()` (float32-preserving) — **never
  `math.fabs`** (returns float64), no float64 literals in the `|Δdist| ≤ tol`
  test. A float64 leak here flips borderline pairs and drifts `matched` off 1010
  (`09` "Fidelity notes").
- **Scoring is float64; rotation is float64.**
- **The strict-inequality tie rule** in the save (`_dock_orient_loop`, ported from
  `dock.py:_save_set_score`/`ligscoretype.f`) must be exact — it is why 73 poses
  survive, not 100.
- **No `fastmath` on the matcher.** It reorders floating-point sums and can flip
  a save tie. *[stale as written]* — the scoring/minimizer path now opts into a
  scoped subset (`_FM = {contract, reassoc, nsz, arcp}`, worth 1.05×); the rule
  survives for the matcher, whose float32 distance compares fix `matched`. See
  [`15`](15-kernel-deviations.md) #13.

## Numba-specific gotchas encountered

- **Frozen dataclasses are invisible to `@njit`** → unpack to raw arrays/scalars
  in the Python wrappers (`06-pydock-architecture.md` flagged this).
- **`np.where` / `np.clip`** in the scoring helpers → rewritten as explicit `if`
  branches and `min`/`max` (the H-vs-heavy solv branch, the vdW `0.999999` clamp).
- **`np.floor` + `astype`** → `int(math.floor(x))`.
- **2-D slice assignment** `arr[:, :] = 0` is unreliable in `@njit` → use
  `arr.fill(0)`.
- **Dict returns** aren't ergonomic → `_run_matching_kernel` returns a tuple; the
  wrapper builds the `{"lig_center", …}` dict.
- **Module-level `int`/`bool` globals are frozen as compile-time constants**, so
  `if OPT_X == 1:` dead-code-folds per build — this is what the benchmark harness
  (`12`) exploits to compile one variant per subprocess.

## Compilation cache + warmup

Every kernel is `@njit(cache=True)`, so the compiled objects persist to
`__pycache__` (git-ignored): the first call in a fresh process compiles (~5–15 s,
one-time), later processes load from disk. `_kernels.warmup()` runs one throwaway
B100 dock to force every signature to compile; `bench_b100.py` and any batch
driver call it once before timing so JIT compile is excluded.

> **Running caveat.** On this NFS node `uv run` triggers a very slow environment
> re-resolve/re-sync. Run the tests and bench with the venv Python directly —
> `.venv/bin/python bench_b100.py` — not `uv run`. This is an environment quirk,
> not a numba issue (numba 0.66.0 works fine with numpy 2.4.6).

## Timing

Measured on `epyc-a40`, B100, `match_method 2`, goal 1000 (`bench_b100.py`).
*[stale]* — the later round took the full B100 dock to **12.5 ms**; and B100 is
the wrong yardstick for performance work anyway (its grids are cache-resident).
Benchmark the full `xreal_*` ligands — see [`15`](15-kernel-deviations.md).

| Stage | pure Python | naive `@njit` | optimized (shipped) | dock64 |
| --- | ---: | ---: | ---: | ---: |
| matcher (`run_matching`) | 10.2 s | ~44 ms | **28.7 ms** | — |
| scoring loop | ~1.4 s | ~7 ms | ~7 ms | — |
| **full `dock_ligand`** | **11.67 s** | **50.7 ms** | **38.3 ms** | ~50 ms |
| grid load (one-time) | 2.25 s | 2.3 s | 2.3 s | — |
| JIT warmup (one-time, cached) | — | ~3 s | ~3 s | — |

`bench_b100.py` prints this breakdown against the 0.05 s target with a hard
correctness gate. The two optimizations that got it from 50.7 → 38.3 ms are in
[`12`](12-speed-benchmark.md); their implementation is below.

## How to profile `@njit` code (methodology)

This was the hard part and is worth recording — standard Python profilers are
blind to compiled kernels. What worked, in order:

1. **Exact call counts + a first-order map:** run one dock with
   `NUMBA_DISABLE_JIT=1` under `cProfile`. Every `@njit` function then executes as
   plain Python, so cProfile sees them all. Call counts are JIT-independent (same
   code path); the `tottime` distribution is indicative but **not** a faithful map
   of *compiled* time — control-flow-heavy functions (the `_combine_matches`
   enumeration walk) shed interpreter overhead disproportionately when compiled.
2. **Isolated Python-level microbenchmarks are invalid.** Timing an `@njit`
   function called from Python is dominated by the **~0.5 µs Python→njit dispatch
   floor**; it made `_score_conf_kernel` "cost" 30 ms against a 10 ms scoring loop
   and `_other_dist_check` "cost" 644 ms against a 40 ms matcher. Do not trust it.
3. **`njit`-driver microbenchmarks are the fix.** Wrap the target in an `@njit`
   loop so the calls are njit→njit (no dispatch floor). This gave true per-call
   costs — `_other_dist_check` 5.2 ns, `_orient` 880 ns, `_degeneracy_check`
   0.96 ns/row — which, multiplied by the exact call counts from step 1, attribute
   the compiled matcher precisely.
4. **`py-spy --native` cannot name numba JIT frames** on this system (they live in
   anonymous JIT memory with no symbol table it can read; `NUMBA_DEBUGINFO=1`
   didn't help). It did confirm real per-dock overhead in the numpy C glue around
   the kernels (`ascontiguousarray` copies, the fancy-index in `_assemble_pose_xyz`).

The payoff: this method pinned the matcher's 40 ms as ~13 ms wasteful array fill,
~18 ms enumeration walk, ~6 ms `_other_dist_check`, ~2 ms dedup, ~1 ms `_orient` —
which **overturned the pre-profiling hypothesis** (the O(n²) dedup was a sideshow;
the fill was the culprit). The lesson: profile before optimizing.

## The two shipped optimizations

### Right-sizing `sphmatches` (−25%)

`_sphs_from_dists` reset its scratch with `sphmatches.fill(0)`, and the array was
sized to the `MAXPTS=100` worst case — `(5001, 3)` = 15,003 elements zeroed
**every seed × 1694 seeds ≈ 200 MB of memset per dock**, to reset an array that
never uses more than `1 + (L-1)*(R-1) = 181` rows. `_run_matching_kernel` now
sizes it to `(L*R + 2, 3)` (= 211 for B100) and keeps the fill; provably safe (the
adjacency list can't exceed `L*R` pairs). One line, exact, biggest single win.

**This bug is inherited straight from DOCK 3.8.** pyDOCK's fill was a faithful
port of `sphsfromdists.f:40-43`, whose own comment reads `!clear the whole
array`; with `MAXPTS = 100` (`dock3/src/spheres.f:6`) it zeroes `(5001, 2)` ≈
10 k ints per seed — ~17 M writes/dock, a few ms even in optimized Fortran (the
loop vectorizes to a memset but is still O(array size), not O(matchcount)). So the
right-sizing is a real improvement DOCK 3.8 could adopt, not a Python artifact.
See [`12`](12-speed-benchmark.md) for the measurement. *(This finding — and the
whole profiling/optimization session it came from — is recorded here so the next
maintainer doesn't re-derive it.)*

### O(1) degeneracy dedup (−7%)

The original `_degeneracy_check` (`degeneracycheck.f`) linearly scanned all prior
node-hashes to reject duplicate orientations — O(hashcount) per candidate,
hashcount → 1010, so ~O(n²). It is now an **open-addressing `int64` hash set**
(`_kernels._degeneracy_check` + `_node_key`): each clique's four node-hashes
(`lig + rec*MAXPTS`, each < 2¹⁴) are **sorted** and packed into one int64 — a
canonical, order-independent key, so two cliques collide iff they are the same
node *set*, reproducing the original's set-equality test exactly. Verified
identical (`1010/7268/73`, bit-identical scores). ~40 contained lines; the one
"complex but justified" change. The table persists across seeds/sweeps like the
old hash list, and is sized to a power of two ≥ `2·orient_buffer_size`.

### What was rejected (and why)

`error_model="numpy"`, scratch-buffer reuse, float32 grids, and `fastmath` each
measured **~0 ms** on B100 (`12` has the full table). `float32`/`fastmath` also
carry a latent tie-risk for zero upside. "B — contiguous signatures" is a no-op:
numba already specializes on the C-contiguous arrays we pass. None shipped.

> **[stale]** Three of these were revisited on the full `xreal_*` ligands, where
> the grid working-set actually spills cache, and two conclusions flipped:
> scratch buffers and scoped `fastmath` shipped, float32 grids measured **11%
> slower** (not neutral), and **"B is a no-op" was simply wrong** — the phi
> precomp was arriving `A`-layout. See
> [`15`](15-kernel-deviations.md) "Where 11 and 12 went stale".

## Ideas to go further

> **[stale — items 1, 3 and 5 are resolved.]** 1 shipped (depth-first
> enumeration, 4.0× on the matcher); 3 must **not** be done (the `xos/xor` stores
> feed the mol2 OXR/OXS lines, see [`13`](13-mol2-writer.md)); 5 was measured and
> loses. 2 and 4 remain open. Details in [`15`](15-kernel-deviations.md).

After sphm+dedup the matcher (~28 ms) is dominated by the **clique enumeration
itself**: `_combine_matches`' `places[]` walk (~18 ms) + 1.19 M
`_other_dist_check` calls (~6 ms). Roughly by value:

1. **Prune the enumeration** (the ~24 ms core, the only double-digit-ms lever
   left). It enumerates every 4-subset of the seed's distance-compatible
   adjacency list and rejects most via `_other_dist_check`; building a
   pairwise-compatibility graph over the adjacency entries once per seed and
   enumerating only cliques within it would slash the 1.19 M candidates.
   Algorithmic — must preserve the exact 1010 (enumeration order + dedup), so it
   needs the same A/B rigor as everything above.
2. **Multi-ligand parallelism** (`nogil=True` + a thread pool over a ligand
   batch). Ligands are independent — no shared state, counts untouched. Doesn't
   help one B100's latency, but linearly scales a real screen of millions. Highest
   throughput ROI.
3. **Drop the dead `matched_lig_out`/`matched_rec_out` stores.** `_set_rotation` writes the matched
   clique coords (24 floats × 1010 orientations), but `dock_ligand` only consumes
   `coml/comr/rot` — those outputs are unused for docking. Removing them is a
   small, safe trim.
4. **Trim per-dock Python glue** (the `ascontiguousarray` copies and bulk pose
   construction py-spy flagged) — negligible for one B100, real at batch scale.
5. **float32 grids for large ligands only** — neutral here (grid cells are
   cache-resident at 25 atoms), but could help scoring once the grid working-set
   spills cache; gate behind a per-run correctness re-check.

## Pointers

- Kernels: `pyDOCK/sampling/_kernels.py`. Wrappers: `pyDOCK/sampling/dock.py`,
  `pyDOCK/sampling/match.py`. Bench: `bench_b100.py`.
- Benchmark data + recommendation: [`12-speed-benchmark.md`](12-speed-benchmark.md).
- DOCK 3.8: `dock3/src/sphsfromdists.f` (the shared over-clear),
  `dock3/src/spheres.f` (MAXPTS), `dock3/src/degeneracycheck.f`,
  `dock3/src/score_conf.f` (vdW-first short-circuit).
- Fidelity background: [`09-sampling-matching.md`](09-sampling-matching.md).
