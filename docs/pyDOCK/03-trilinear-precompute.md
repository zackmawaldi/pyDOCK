# 03 — Trilinear interpolation as 8-coefficient precompute

This doc explains the indexing/arithmetic trick that DOCK uses (and pyDOCK
inherits) to make grid sampling cheap, and how it maps from Fortran
1-based column-major arrays to NumPy 0-based row-major arrays without
off-by-one bugs.

## Start here: the intuition (1D)

The grid stores the receptor field only at discrete lattice points — a
3D graph-paper with a number at every intersection, spaced `h` apart
(0.2 Å for vdW; per-grid values in [`04`](04-grid-files.md)). A ligand
atom almost never lands on a lattice point; it falls *inside* a cube
whose eight corners are lattice points. The grid hands you the corners,
not the atom, so at run time you must estimate the value between them.
That estimate is trilinear interpolation, and it is genuinely a run-time
step — it depends on where the atom lands, which isn't known until
docking.

The whole idea shows up in **1D**. Two grid points `g0`, `g1` with the
query a fraction `f` between them (`f=0` sits on `g0`, `f=1` on `g1`):

```
value = g0·(1−f) + g1·f          # blend by nearness
```

Expand the algebra:

```
value = (g1 − g0)·f + g0  =  a·f + b,   with a = g1−g0,  b = g0
```

`a` and `b` depend **only on the two corner values**, not on `f`. The
corners are fixed the moment the grid loads; `f` isn't known until run
time. So compute `a, b` once per cell at load, and every atom that later
falls in that cell costs one multiply + one add. That is the precompute —
and note it does *not* precompute the answer (impossible: `f` is unknown),
only the corner-only part of the recipe.

Trilinear is this exact move with 8 corners instead of 2: the blend
expands to an 8-term polynomial whose coefficients are corner-only, so
they precompute once per cube. The next two sections make that rigorous;
this one is the "why".

### Three different "precomputes"

These get conflated and are unrelated — they key off different things and
run at different times:

1. **The grid file** — the receptor field *sampled at lattice points*,
   written once per receptor by the grid-generation tools. This is "the
   grid is precomputed" in the usual DOCK sense.
2. **The coefficient fold** (this doc, next sections) — a *rearrangement
   of the interpolation arithmetic* so the corner-only part is done once
   per cube at file-load, leaving a cheap polynomial per atom at run time.
   Same interpolated value to the bit; only the work is reorganized.
3. **The per-ligand score tables** (final section, `_tables.py`) — a
   pyDOCK-only layer rebuilt once per *(ligand, grids)* pair that flattens
   the per-atom property lookups and folds the grid coordinate transform
   into one FMA. Nothing to do with interpolation accuracy; it only feeds
   the `@njit` kernels cheaper operands.

## The problem

Given a 3D scalar field stored on a regular grid `g[i,j,k]` with spacing
`h`, evaluate `g` at an arbitrary point `r = (x, y, z)`. The standard
approach is trilinear interpolation across the cube containing `r`:

```
f(x, y, z) = Σ over 8 corners c:  g[c] · w(c, fx, fy, fz)
```

where `(fx, fy, fz) ∈ [0, 1]³` are the fractional coordinates within the
cube and `w` is the trilinear weight per corner. Done naively this is 8
multiplies and 7 adds per sample, plus 8 grid loads.

## DOCK's rearrangement

Expand the corner sum into a polynomial in `(fx, fy, fz)`:

```
f = a1·fx·fy·fz + a2·fx·fy + a3·fx·fz + a4·fy·fz
  + a5·fx + a6·fy + a7·fz + a8
```

Each `aₖ` is a fixed linear combination of the cube's 8 corner values. If
we precompute `(a1..a8)` for every cube once at file-load time, sampling
becomes one polynomial evaluation per atom — same arithmetic count, but
with all data dependencies local and the grid loads pulled out of the
hot path.

The exact builder is `dock3/src/grid_reader.f:695-717`:

```fortran
do nz = 1, phimap0%nsize-1
  do ny = 1, phimap0%nsize-1
    do nx = 1, phimap0%nsize-1
      a8 = phigrid(nx,ny,nz)
      a7 = phigrid(nx,ny,nz+1) - a8
      a6 = phigrid(nx,ny+1,nz) - a8
      a5 = phigrid(nx+1,ny,nz) - a8
      a4 = phigrid(nx,ny+1,nz+1) - a7 - phigrid(nx,ny+1,nz)
      a3 = phigrid(nx+1,ny,nz+1) - a7 - phigrid(nx+1,ny,nz)
      a2 = phigrid(nx+1,ny+1,nz) - a6 - phigrid(nx+1,ny,nz)
      a1 = phigrid(nx+1,ny+1,nz+1) - a4 - phigrid(nx+1,ny,nz+1)
     &     + phigrid(nx+1,ny,nz) - phigrid(nx+1,ny+1,nz)
      phimap_precomp(1, nx, ny, nz) = a1
      ...
```

pyDOCK's equivalent is in `pyDOCK/_precomp.py:build_precomp_cube`,
vectorized over all cubes simultaneously:

```python
a8 = g[:-1, :-1, :-1]
a7 = g[:-1, :-1, 1:] - a8
a6 = g[:-1, 1:, :-1] - a8
a5 = g[1:, :-1, :-1] - a8
a4 = g[:-1, 1:, 1:] - a7 - g[:-1, 1:, :-1]
a3 = g[1:, :-1, 1:] - a7 - g[1:, :-1, :-1]
a2 = g[1:, 1:, :-1] - a6 - g[1:, :-1, :-1]
a1 = (g[1:, 1:, 1:] - a4 - g[1:, :-1, 1:]
      + g[1:, :-1, :-1] - g[1:, 1:, :-1])
return np.stack([a1, a2, a3, a4, a5, a6, a7, a8], axis=-1)
```

Output shape `(Nx-1, Ny-1, Nz-1, 8)`. The `-1` along each spatial axis is
because cube `(i,j,k)` spans grid points `i..i+1`, `j..j+1`, `k..k+1` — so
you can only define cubes for `i ∈ [0, Nx-2]`.

## Sampling

Given `(N, 3)` atom coordinates `xyz`:

1. Transform world coordinates into grid index space:
   ```python
   xn = (xyz - origin) * scale     # for phi and vdW
   xn = smax - xyz * sperang       # for solv (sign-flipped, see 04 and 07)
   ```
2. Split into integer cube index and fractional position:
   ```python
   n = np.floor(xn).astype(np.int64)
   f = xn - n
   ```
3. Gather the 8 coefficients for each atom's cube:
   ```python
   coef = precomp[n[:,0], n[:,1], n[:,2], :]   # shape (N, 8)
   ```
4. Evaluate the polynomial:
   ```python
   a1, a2, a3, a4, a5, a6, a7, a8 = (coef[:, i] for i in range(8))
   v = (a1*fx*fy*fz + a2*fx*fy + a3*fx*fz + a4*fy*fz
        + a5*fx + a6*fy + a7*fz + a8)
   ```

All vectorized — no Python loop over atoms. See `pyDOCK/scoring.py:_trilinear`.

## Indexing gotchas

### Fortran 1-based → Python 0-based

DOCK's builder loop runs `nx = 1, nsize-1`, so the precompute table is
indexed by Fortran index 1..nsize-1. pyDOCK stores the array indexed
0..nsize-2 (NumPy 0-based). The runtime sampler in DOCK does:

```fortran
nx = int(xn(1))                 ! 1-based corner index from real coord
coef = phimap_precomp(:, nx, ny, nz)
```

The equivalent in pyDOCK is to compute `cell = floor(grid_coord).astype(int)` *with
`grid_coord` already in 0-based grid coordinates*, then index directly. For phi
specifically, the precompute is built for Fortran 1..nsize-1, so when we
floor a Python-side `grid_coord`, we get a value in `0..nsize-1`, and we use
`cell0 = cell - 1` to land on the correct cube. See `_phi_potential` in
`pyDOCK/scoring.py`:

```python
grid_coord = (xyz - phi.center) * phi.pts_per_angstrom + phi.index_offset
cell  = np.floor(grid_coord).astype(np.int64)
frac  = grid_coord - cell
cell0 = cell - 1
coeffs = phi.precomp[cell0[:,0], cell0[:,1], cell0[:,2], :]
```

For vdW we drop the `+1` from Fortran's `array_index` formula
(`chemscore.f:121`) directly, so there's no separate `-1`:

```python
idx = gp[0]*gp[1]*n[:,2] + gp[0]*n[:,1] + n[:,0]
```

For solv the sign-flipped transform `sl = smax - xyz·sperang` already
puts the integer part into the right range; no shift needed.

The rule of thumb: pick one convention per grid family and stick with it.
Trying to "absorb" the index shift into the coordinate transform leads to
half-step errors.

### Fortran column-major

DOCK reads `phigrid` from `trim.electrostatics.phi` as `nsize³` floats and
stores them with Fortran column-major iteration: the fastest axis is `i`,
then `j`, then `k`. So:

```
phigrid(i, j, k)  ↔  flat[i + nsize·j + nsize²·k]
```

In NumPy, the equivalent is `reshape(..., order="F")`:

```python
phigrid = flat.reshape((nsize, nsize, nsize), order="F")
```

After that, `phigrid[i, j, k]` gives the same value as Fortran's
`phigrid(i+1, j+1, k+1)` (modulo 1-based vs 0-based naming).

Spot check: read one corner from the raw bytes of `trim.electrostatics.phi`
and confirm it equals `phigrid[0,0,0]` after the reshape. If a global axis
permutation is wrong, the electrostatic component drifts by ~10 kcal/mol
on every pose — easy to catch.

### vdW flat indexing

`vdw.vdw`'s aval and bval are stored as 1D arrays in the same column-major
order. DOCK indexes by `gp(1)*gp(2)*nz + gp(1)*ny + nx + 1`
(`chemscore.f:121-122`). pyDOCK's `_precomp.py:build_precomp_flat` keeps
the flat storage but builds the precompute on a `(gx, gy, gz)` cube view
and writes back to the flat layout, so the runtime path is exactly:

```python
idx = gp[0]*gp[1]*n[:,2] + gp[0]*n[:,1] + n[:,0]   # Fortran's +1 dropped
coef = vdw.a_precomp[idx]
```

### Solv: sign-flipped transform

The solvation grid uses a different convention: `sl = smax - xyz · sperang`
(`solvation_score.f:60-62`). `sperang` is an *integer* — points per
ångström — and `smax` is a 3-vector "max" offset. The transform is
equivalent to a flip + scale + shift; the floor-and-fraction logic is
otherwise identical. The integer part of `sl` directly indexes the precomp
(no Fortran-to-Python `n-1` shift), because the precomp is built indexed
0..scadif[d]-1 to match the Fortran grid's `0:scadif` allocation.

## Cost summary

Per atom per grid sample (vectorized): 1 coordinate transform (3 mul +
3 add), 1 floor, 1 indexed gather of 8 floats, 1 polynomial evaluation
(8 mul + 7 add). The data is laid out so all 8 floats for a cube are
adjacent in memory, so the gather is one cache line on x86. This is why
DOCK can score millions of poses per minute.

For sampling work (future), the inner loop would call `_trilinear` once
per scoring component per atom per orientation. The precompute tables
already fit the JIT-friendly pattern: pure-numeric, no Python objects in
the hot path. See `06-pydock-architecture.md` for what would need to
change to enable `@njit`.

## Why not nearest-neighbor (or splines)?

A fair question: skip interpolation entirely — snap each atom to its
nearest lattice point (one read, no blend) and use a finer grid to make
up for the crudeness. In theory yes; in practice it is the wrong trade,
for reasons that compound. Grid spacings differ per family (values from
`test_cases/dockfiles/`, formats in [`04`](04-grid-files.md)):

```
vdW / bump      0.20 Å    135×146×168     steepest field (r⁻¹² wall)
electrostatics  0.458 Å   75³             smoother, coarser lattice OK
solvation       0.50 Å    54×58×67
```

- **Accuracy order.** Nearest-neighbor is first-order (error ~ `h`);
  trilinear is second-order (error ~ `h²`). Matching trilinear-at-0.2 Å
  with nearest-neighbor needs a *much* finer grid — several-fold to ~10×
  per axis, depending on how steep the field is.
- **Cubic blow-up.** Grids scale as `h⁻³`: every 2× refinement is 8× the
  points. The vdW field is ~26 MB as raw A/B values at 0.2 Å (the 424 MB
  figure below is the *precompute*, an 8-coeff-per-cell speed choice — see
  [`04`](04-grid-files.md)); a nearest-neighbor grid 4× finer → ~1.7 GB,
  10× finer → ~26 GB of raw values, just to reach the accuracy trilinear
  extracts from 26 MB.
- **The bottleneck is memory, not arithmetic.** With the coefficient fold
  the trilinear math is nearly free; the scoring kernel is bound by the
  random walk over the 424 MB vdW precompute and misses cache on almost
  every atom ([`15`](15-kernel-deviations.md) §13; `pyDOCK/grids/vdw.py`).
  Nearest-neighbor drops the cheap part (arithmetic) and inflates the
  expensive part (table size) — exactly backwards.
- **Smoothness.** Nearest-neighbor yields a *staircase* field: flat
  inside a cell, discontinuous at faces. Sub-cell pose differences score
  identically, and the minimizer ([`14`](14-minimization.md)) sees flat
  plateaus with cliffs instead of a gradient to descend. Trilinear is
  continuous, so small pose changes move the score proportionately.

The same logic bounds the *other* direction: cubic/spline interpolation
needs 64 neighbors and more coefficients to buy accuracy that 0.2 Å
trilinear already provides for these fields. Trilinear sits at the knee
of the accuracy/size curve.

## A third precompute: per-ligand score tables (`_tables.py`)

The two precomputes above are per-*receptor* (the grid file) and
per-*cube-at-load* (the coefficient fold) — both independent of which
ligand is docking. There is a third, keyed to the **(ligand, grids) pair**
and rebuilt for every ligand: `pyDOCK/sampling/_tables.py:build_score_tables`
returns a `ScoreTables`. It changes no scores; it exists purely to keep the
`@njit` scoring kernels ([`11`](11-numba-acceleration.md)) fed with flat
arrays instead of pointer chains, and it holds two independent tricks.

Two orienting facts up front. First, this layer lives on the **fast
sampling path** (`_kernels.py`); the pure-NumPy reference (`scoring.py`,
the Sampling section above) keeps the readable inline lookups and the
explicit `(xyz − origin)·scale` transform — so the two paths are the
"before" and "after" of the same math. Second, it has **no DOCK 3.8
counterpart**: the Fortran does these lookups inline, every time. The
ledger tracks the fidelity — exact for trick 1, ~1 ulp for trick 2 —
in [`15`](15-kernel-deviations.md) §9 and §7.

### Trick 1 — collapse the per-atom lookup chain into a flat table

To score one coordinate the kernel needs its charge, its vdW well
parameters (`sqrt_a`/`sqrt_b`), and its desolvation terms. Reached
naively, that is a chain of **dependent** array reads:

```
coord position ──▶ coord_atom[a] ──▶ vdwtype[atom] ──▶ sqrt_a[vdwtype−1]
```

Each load's *address* depends on the previous load's *result*, so the CPU
cannot prefetch or pipeline them — they serialize (pointer chasing). And
it happens per atom, per conformer, **per orientation**.

The key observation: the chain is **loop-invariant across orientations**.
One dock scores the same ligand in up to `match_goal` (~1000+) orientations
and then minimizes the top `number_save` poses, and through all of that
"coordinate → its `sqrt_a`" never changes — only the xyz get rotated. So
resolve it *once*, with NumPy advanced indexing (a **gather**), into an
array indexed directly by coordinate position (`build_score_tables`):

```python
vdwtypes   = lig.vdwtype[coord_atom]          # (Ncoord,)  coord → vdwtype   (one gather)
pos_sqrt_a = vdw_params.sqrt_a[vdwtypes - 1]  # (Ncoord,)  coord → sqrt_a     (composes the chain)
```

Indexing an array *by another array* composes the hops: `pos_sqrt_a[i]`
now equals `sqrt_a[vdwtype[coord_atom[i]] − 1]` for every `i`, materialized
as one flat array. Worked mini-example (`sₖ` = `sqrt_a` for vdw type `k`):

```
coord_atom = [0, 0, 1, 2]         coords 0,1 → atom0;  2 → atom1;  3 → atom2
vdwtype    = [6, 3, 6]            per-atom, 1-based:   atom0=6, atom1=3, atom2=6
sqrt_a     = [s1,s2,s3,s4,s5,s6]  per-type, 0-based index = type−1

vdwtype[coord_atom] = [6, 6, 3, 6]
             − 1    = [5, 5, 2, 5]
sqrt_a[...]         = [s6, s6, s3, s6]   = pos_sqrt_a
```

`pos_sqrt_a[3]` is already `s6` — exactly what the three-hop chain would
return for coord 3. The hot loop (`_kernels._stage_a_conf`) then does one
flat load:

```python
vdw += pos_sqrt_a[a] * a_term - pos_sqrt_b[a] * b_term
```

The chain is still walked — but `Ncoord` times total (in vectorized C, at
build), not `Ncoord × n_orientations` times (in the kernel). Two smaller
folds ride along in the same build, both bit-exact:

- **Sign fold.** `pos_polar = −polsolv[coord_atom]` bakes in the unary
  minus the kernel used to apply on every read. IEEE negation is an exact
  sign flip, so negating once here is bit-identical.
- **Branch elision.** `pos_use_hydrogen = has_hydrogen & (vdwtype ∈ {6,7})`
  collapses `solvation_score.f`'s H-grid test into one per-coordinate
  bool, dropping the `has_hydrogen` flag out of every kernel signature.

(One subtlety worth knowing: these arrays are indexed by *coordinate
position*, not atom index — `Ncoord > Natom`, because a db2 stores coords
per (atom, conformer). See [`05`](05-ligand-files.md) for the hierarchy.)

### Trick 2 — fold the grid transform into one FMA (the affines)

The Sampling section converts a world coordinate into grid-index space
with `xn = (p − origin)·scale` — a subtract *then* a multiply, per axis,
for every atom of every orientation. But `origin` and `scale` are grid
constants, so expand and regroup:

```
xn = (p − origin)·scale = p·scale + (−origin·scale) = p·scale + affine
```

`affine` is computed once in `build_score_tables` and the kernel evaluates
a single fused multiply-add per axis (`_kernels._vdw_at`, `_phi_at`):

```python
xn0 = px * invgrid + vdw_affine[0]     # one FMA, one constant load
```

Worked example on the x-axis (`origin = −10.0 Å`, `scale = 2.0 nodes/Å`,
atom at `p = −3.7 Å`):

```
default:  xn = (−3.7 − (−10.0))·2.0 = 6.3·2.0        = 12.6
folded:   vdw_affine_x = −(−10.0)·2.0 = 20.0
          xn = (−3.7)·2.0 + 20.0     = −7.4 + 20.0    = 12.6
```

Same `xn`; the difference is `sub → mul` (two ops, two constant loads) vs
one FMA (one constant load). Two grids get an affine; they differ because
their index origins differ:

| | `build_score_tables` expression | why the form differs |
|---|---|---|
| `phi_affine` | `index_offset − center·pts_per_angstrom` | phi indices are **centered**, so a nonzero node-offset (`goff = index_offset`) survives |
| `vdw_affine` | `−origin·pts_per_angstrom` | vdw indexes from the **corner** (node 0 = origin), so the additive term is 0 |

Solvation gets **none**: its transform `sl = smax − p·sperang`
(`_kernels._solv_at`) is *already* one FMA per axis — nothing to fold.
That is why `ScoreTables` carries `phi_affine`/`vdw_affine` but no
`solv_affine`.

Unlike trick 1, the affine fold is **not bit-exact**: rewriting
`(p − origin)·scale` as `p·scale + affine` re-associates the float ops, so
`xn` moves by ~1 ulp. It is the one non-exact spot in this layer — the
"reassociated" fidelity class — and [`15`](15-kernel-deviations.md) §7
carries the measured worth (1.11× scoring) and the total drift bound
(1.4e-11 on a B100 Total, no counter moved). `vdw_xn_max` (the
`(grdpts−2)+0.999999` cell-index ceiling) is built in the same block as a
companion clamp constant; §6 there explains why the clamp is on `xn`, not
`n`.

### Why once-per-ligand pays off

`dock_ligand` builds `ScoreTables` once (`dock.py`, O(Ncoord)) and hands
the same immutable object to the orientation-scoring kernel **and** to
every per-pose `minimize()` call (up to `number_save` poses). So both
tricks pay their build cost once and are reused across ~1000+ orientations
and up to `number_save` minimizations — which is the whole reason
materializing the flat tables and folded constants comes out ahead. The
build itself is O(Ncoord): a handful of gathers and three affine vectors,
negligible against the scoring it feeds.

## Pointers

- pyDOCK: `pyDOCK/_precomp.py`, `pyDOCK/scoring.py`. Per-ligand tables:
  `pyDOCK/sampling/_tables.py:build_score_tables` (built by
  `sampling/dock.py`, consumed by `sampling/_kernels.py`).
- DOCK 3.8: `dock3/src/grid_reader.f:695-717` (phi precompute),
  `dock3/src/chemscore.f:73-160` (vdW sampling), `dock3/src/phiscore.f:42-77`
  (phi sampling), `dock3/src/solvation_score.f:60-110` (solv sampling).
- Fidelity + worth of the per-ligand tables: [`15`](15-kernel-deviations.md)
  §7 (affines, reassociated) and §9 (position-aligned tables, exact);
  naming in [`16`](16-name-glossary.md).
- DISI: `disi_pages/Grid.txt` mentions trilinear interpolation but does not
  describe the precompute trick.
