# 08 — Verification

This doc describes `dock_tests.py`, the verification harness, and tells
you (a) how to read its output, (b) where the residual error comes from
and how to drive it to zero, (c) how to add a new test subset, and
(d) what to look at first when a component is off.

## The harness

`dock_tests.py` at the repo root, ~80 lines. It:

1. Calls `load_dockfiles(test_cases/dockfiles)` once.
2. For each subset in `("xreal_0", "xreal_+1", "xreal_-1")`:
   1. Streams poses from `test_cases/docked/<subset>/poses.mol2` via
      `iter_poses`.
   2. For each pose, takes the basename of `pose.reported["Ligand Source
          File"]` and loads `test_cases/built/<subset>/<basename>` via
      `read_db2` (cached per basename).
   3. Asserts `lig.atom_name == pose.atom_name`.
   4. Calls `score_pose(pose.xyz, lig, dockfiles)` and computes the
      per-component delta against `pose.reported`.
3. After each subset, prints max and mean absolute error per component
   and the worst-case pose by `|Δtotal|`.
4. After all subsets, prints combined statistics.

Run it: `uv run dock_tests.py`. Sample output is in the top-level
`README.md`.

## Current error budget

Across all 178 poses, with float32 precompute arrays:

| Component         | Max abs (kcal/mol) | Mean abs |
| ----------------- | ------------------ | -------- |
| Electrostatic     | 1.5e-3             | 2.5e-4   |
| Van der Waals     | 6.1e-3             | 5.3e-4   |
| Polar desolv.     | 4.0e-4             | 5.5e-5   |
| Apolar desolv.    | 2.7e-5             | 7.6e-6   |
| **Total**         | **5.2e-3**         | **5.9e-4** |

Worst pose: `LBB140` in `xreal_+1`, `Δtotal = −0.0052 kcal/mol`. The pose
reports `Total Energy = −36.34` so the relative error is 1.4e-4 — well
under the 4-sig-fig target.

### Where the drift comes from

- **Electrostatic and vdW**: dominated by float32 accumulation in
  `build_precomp_cube` and `build_precomp_flat`. The phi precompute is
  built from a `nsize-1 = 74` cube of float32 corner values, and the vdW
  precompute is built from a `135 × 146 × 168 = 3.3 million` cube. Each
  precompute element is a small linear combination of corners, and the
  rounding accumulates. Each atom then sums `qᵢ · φᵢ` or `√A · A(rᵢ)`
  across ~50 atoms.
- **Polar/apolar desolvation**: essentially bit-exact. The solv grid is
  smaller (`54 × 58 × 67`), the corner values are in `[0, 1]`, and the
  per-atom multiplication by `polsolv` or `apolsolv` doesn't accumulate
  significant rounding.

### Path to bit-exact

Change the dtype in `build_precomp_cube` and `build_precomp_flat` to
float64 (currently the precompute tables inherit from the input grid
dtype, which is float32 because that's what the file format stores). The
gather + polynomial in `_trilinear` already runs at float64 (NumPy
promotes), so only the stored table dtype needs to change.

Tradeoff: precompute tables double in size. Phi `(74³ × 8)` goes from
~13 MB → 26 MB; vdW `(3.3M × 8)` × 2 grids goes from ~210 MB → 420 MB.
Likely fine for development; might matter for production sampling.

If we ever target true bit-exact (every reported digit), we'd also need
to match Fortran's order of operations exactly inside the precompute
builder — DOCK already worries about this:

```fortran
c     If problem continues, one can explore in this order:
c       1. change the declaration of a1 to double
c       2. Change a1-a8 to double
c       3. compile this file without --fastsse (probably just --fast instead)
```

(`dock3/src/grid_reader.f:688-693`).

## Adding a new test subset

To verify against a different docking run:

1. Drop dockfiles into `test_cases/dockfiles/` (overwriting if the grids
   actually changed) — or, if the grids are the same and only the
   ligand/pose set changed, leave them.
2. Drop `<subset>/poses.mol2` into `test_cases/docked/<subset>/`.
3. Drop the db2 files referenced by the poses into
   `test_cases/built/<subset>/`. Names must match the basenames in each
   pose's `Ligand Source File` field.
4. Add `<subset>` to the `SUBSETS` tuple in `dock_tests.py`.
5. Run `uv run dock_tests.py`.

If the dockfiles differ between subsets (e.g. a flexible-receptor study),
restructure the harness to call `load_dockfiles` per subset and pass
`dock` to `_run_subset`.

## Diagnostic decoder

If a component is off when you run the harness on a new dataset, the
error pattern points at the bug:

| What's off                       | Likely cause |
| -------------------------------- | ------------ |
| Only Van der Waals               | vdw.bmp / vdw.vdw reader, the 0.999999 clamp in `_vdw_terms`, or `√A`/`√B` indexing (off-by-one on `vdwtype - 1`). |
| Only Polar Desolv / Apolar Desolv | Solv grid sign convention (`smax - xyz·sperang`), hydrogen branching mask (`vdwtype ∈ {6, 7}`), or `np.clip(val, 0, 1)`. |
| Only Electrostatic               | Phi byte order (must be big-endian), `reshape(order="F")` for column-major, `goff` and `n-1` shifts. |
| All four uniformly wrong on one pose | db2/mol2 atom ordering. The `assert (lig.atom_name == pose.atom_name).all()` in `dock_tests.py` catches this earlier. |
| All four wrong by a constant factor | Conversion constant (`0.5924`) or scale factor pulled from INDOCK that differs from the test's assumption (`all scales = 1.0`). |
| All four wrong, consistent direction | Wrong db2 file loaded — check `pose.reported["Ligand Source File"]` against the actual filename. |
| Errors grow with pose distance from origin | Coordinate transform sign (solv `sl = smax - …`) or grid origin mismatch. |
| Errors only near grid edges | VDW outside-grid clamp or solv `[0, 1]` clamp missing. |

When in doubt, drop into a single pose and compare each intermediate
value (`φ(rᵢ)`, `A(rᵢ)`, `B(rᵢ)`, `v(rᵢ)`) atom-by-atom against a
debugger-printed DOCK run. The four sampler helpers are pure and easy
to call in isolation:

```python
from pyDOCK.scoring import _phi_potential, _vdw_terms, _occluded_frac
phi = _phi_potential(pose.xyz, dockfiles.phi)
a_term, b_term = _vdw_terms(pose.xyz, dockfiles.vdw)
occluded = _occluded_frac(pose.xyz, lig.vdwtype, dockfiles.solv)
```

## Pointers

- `dock_tests.py` at repo root.
- `pyDOCK/scoring.py` — the kernel under test.
- `pyDOCK/_precomp.py` — where the float32 drift originates.
- `dock3/src/grid_reader.f:688-693` — the equivalent precision concern
  in DOCK 3.8.
- All gotchas in `07-gotchas.md` map directly to one of the decoder
  rows above.
