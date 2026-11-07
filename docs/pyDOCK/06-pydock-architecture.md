# 06 — pyDOCK architecture

This doc is the code map. Read it after `01`-`05` (theory and file
formats) — it maps every Python module back to the Fortran routine it
reimplements, then describes data flow and the extension points for
sampling work.

## Module map

```
pyDOCK/
├── __init__.py            # public API: load_dockfiles, read_db2, iter_poses, score_pose
├── _fortran_io.py         # big-endian Fortran sequential unformatted reader
├── _precomp.py            # build_precomp_cube + build_precomp_flat
├── grids/
│   ├── __init__.py        # Dockfiles bundle, load_dockfiles
│   ├── phi.py             # PhiGrid + read_phi
│   ├── vdw.py             # VdwGrid + VdwParams + read_vdw + read_vdw_params
│   ├── solv.py            # SolvGrid + read_solv
│   ├── spheres.py         # MatchingSpheres + read_matching_spheres (.sph)
│   └── symmetry.py        # Symmetry + read_affine (SymDOCK's affine operator)
├── ligand/
│   ├── __init__.py        # Ligand, Pose dataclasses
│   ├── db2.py             # read_db2 -> list[Ligand] (M/A/B/R/X/C/S records)
│   └── mol2.py            # iter_poses generator
└── scoring.py             # ScoreComponents + score_pose + symmetry_vdw
```

The leading-underscore modules (`_fortran_io`, `_precomp`) are private:
they're shared file-format primitives that no one should import from the
outside.

### `pyDOCK/_fortran_io.py`

`read_fortran_record(f, dtype, count, endian=">")` reads one
length-prefixed/suffixed record from a Fortran sequential unformatted
file. Verifies the head and tail markers match. Used by phi and vdw
readers. No DOCK 3.8 equivalent — Fortran handles record framing
natively; in Python we do it explicitly.

### `pyDOCK/_precomp.py`

- `build_precomp_cube(g) -> (Nx-1, Ny-1, Nz-1, 8)` — vectorized
  reimplementation of `dock3/src/grid_reader.f:695-717`. Used by phi and
  solv (both indexed as 3D cubes).
- `build_precomp_flat(val, grdpts) -> (ngrd, 8)` — same math but writes
  the result into a flat 1D-indexed array to match vdW's flat storage
  convention. The internal cube is materialized, the precompute computed
  on the cube, then scattered back into the flat layout.

### `pyDOCK/grids/phi.py`

- `PhiGrid` (`@dataclass(frozen=True)`): `precomp` (Nx-1)³×8 float32,
  `pts_per_angstrom`, `center` (3,), `index_offset = (grid_size+1)/2`, `grid_size`.
- `read_phi(path_phi, path_size)`: reads `phi.size` (integer) then the
  five BE Fortran records from `trim.electrostatics.phi`, reshapes the
  raw float32 buffer with `order="F"`, and calls `build_precomp_cube`.
  Reference: `dock3/src/grid_reader.f:621-741`.

### `pyDOCK/grids/vdw.py`

- `VdwGrid` (`frozen=True`): `a_precomp` and `b_precomp` as `(n_cells, 8)`,
  `spacing`, `pts_per_angstrom = 1/spacing`, `origin` (3,), `n_points` (3,) int64.
- `VdwParams` (`frozen=True`): `sqrt_a`, `sqrt_b` as 0-indexed float64 arrays of
  length 26.
- `read_vdw(path_bmp, path_vdw)`: parses the bmp header (skipping the
  bitmap body), reads two BE Fortran records of `n_cells` float32 from
  `vdw.vdw`, calls `build_precomp_flat` for each. Reference:
  `dock3/src/grid_reader.f:745-944`.
- `read_vdw_params(path)`: walks lines, skips `!`-comments, parses
  `(10x, F8.2, 5x, F8.2)` per line. Reference: `dock3/src/readvw.f`.

### `pyDOCK/grids/solv.py`

- `SolvGrid` (`frozen=True`): `heavy_precomp`, `hydrogen_precomp` (both
  cube-shaped), `has_hydrogen`, `pts_per_angstrom` (int), `max_corner` (3,), `n_points_minus_1`
  (3,) int64.
- `read_solv(path_heavy, path_hydrogen)`: ASCII parser with strict
  column-slice header parse (`(4(i4,2x),3(f8.3,1x))`) and `(13F6.3)` data
  parse. If the hydrogen file is missing, `hydrogen_precomp` is zeros and
  `has_hydrogen=False`. Reference: `dock3/src/grid_reader.f:954-1135`.

### `pyDOCK/grids/__init__.py`

- `Dockfiles` (`frozen=True`): bundle of `PhiGrid`, `VdwGrid`, `VdwParams`,
  `SolvGrid`, and the `MatchingSpheres` the search matches against
  (`matching_spheres`, `None` when built from grids alone — scoring needs no
  spheres). Has a `__str__` summary of the loaded bundle.
- `load_dockfiles(dir)`: resolves each dockfile in the directory by a glob of its
  default name (so index-suffixed copies like `vdw.bmp_1` resolve too), reads all
  four grids **plus** `matching_spheres.sph`, prints the resolved paths
  (`verbose=False` to silence), and returns a `Dockfiles`. The only public entry
  point most users need.
- `spheres.py`: `MatchingSpheres` (sphere `xyz` + chemical-match `color`) and
  `read_matching_spheres` (`clread.f`). A `.sph` cluster is a receptor dockfile,
  so its reader lives here with the grids, not in `sampling/`.

### `pyDOCK/ligand/db2.py`

- `read_db2(path)`: splits the file into stacked entries (on the `E` /
  next-M1 boundary) and parses each — M1 (name + counts), `n_atoms_expected` A
  records, then the R/X/C/S hierarchy. Whitespace-tokenizes A lines. Returns
  `list[Ligand]` (always >=1), so docking any db2 is a uniform loop.
  Reference: `dock3/src/db2formats.f`.

### `pyDOCK/ligand/mol2.py`

- `iter_poses(path)`: generator yielding `Pose` objects. Accumulates
  `##########` comment lines into a `pending` dict, switches into atom-block
  mode on `@<TRIPOS>ATOM`, emits on `@<TRIPOS>BOND` /
  `@<TRIPOS>SUBSTRUCTURE`. Reference: `dock3/src/mol2sav.f:14-26` for the
  header format that DOCK writes.

### `pyDOCK/ligand/__init__.py`

`Ligand` and `Pose` dataclasses (`frozen=True`):

- `Ligand(name, atom_name, sybyl, vdwtype, charge, polsolv, apolsolv)` —
  all arrays of length N, where N is the number of atoms in the first
  db2 entry.
- `Pose(name, atom_name, xyz, reported)` — `xyz` is `(N, 3)`, `reported`
  is a dict of the captured `##########` fields.

### `pyDOCK/scoring.py`

- `ScoreComponents(electrostatic, van_der_waals, polar_desolv,
  apolar_desolv, total)` — `frozen=True`.
- `_trilinear(coeffs, fx, fy, fz)` — vectorized polynomial evaluation
  (see `03-trilinear-precompute.md`).
- `_phi_potential(xyz, phi)` — electrostatic sampling: world → grid
  transform, floor + fraction, indexed gather, polynomial. Returns a 1D
  array of `φ(rᵢ)` values.
- `_vdw_terms(xyz, vdw)` — vdW sampling with outside-grid clamping at
  0.999999 (see `07-gotchas.md`). Returns `(a_term, b_term)` arrays.
- `_occluded_frac(xyz, vdwtype, solv)` — solv sampling with sign-flipped
  transform, hydrogen branching via `np.where`, and `[0, 1]` clamp.
- `score_pose(xyz, lig, dockfiles)` — the public entry point. Calls each of
  the three samplers, applies the per-atom property arrays from `lig`,
  sums.

Reference: `dock3/src/phiscore.f`, `chemscore.f`, `solvation_score.f`,
`score_sets.f`.

## Data flow

```
                                test_cases/dockfiles/
                                       │
                                       ▼
                                load_dockfiles
                                       │
                          ┌────────────┼────────────┐
                          ▼            ▼            ▼
                       PhiGrid     VdwGrid +    SolvGrid
                                   VdwParams
                          └────────────┬────────────┘
                                       │
                                       ▼
                                  Dockfiles  ──────────────┐
                                                           │
test_cases/built/<subset>/*.db2                            │
        │                                                  │
        ▼                                                  │
     read_db2 ──► list[Ligand]                             │
                                                           │
test_cases/docked/<subset>/poses.mol2                      │
        │                                                  │
        ▼                                                  │
   iter_poses ──► Pose ────────────┐                       │
                                   ▼                       ▼
                         score_pose(xyz, lig, dockfiles) ──┘
                                   │
                                   ▼
                            ScoreComponents
```

`Dockfiles` is loaded once per process, `Ligand` is cached per `.db2`,
`Pose` streams through the generator. `score_pose` is pure (no side
effects) and pure-numeric on NumPy arrays.

## Design decisions

- **Vectorized broadcast NumPy over `(N, 3)`.** Every scoring helper takes
  the whole pose at once. No Python-level per-atom loops. This shape is
  what survives a future Numba JIT: numpy-friendly, JIT-friendly,
  branchless except for the hydrogen `np.where`.
- **`@dataclass(frozen=True)` everywhere.** Cheap to construct, hashable,
  immutable. The frozen arrays inside are views over the original file
  buffers (modulo dtype casts).
- **Subpackages `grids/` and `ligand/`.** Each file format has its own
  non-trivial I/O (BE Fortran for phi, ASCII column-slicing for solv,
  text generator for mol2). Splitting them keeps `scoring.py` short and
  every reader file under ~100 lines.
- **No CLI.** The package is a library. `dock_tests.py` is the verification
  harness, not the entry point. When sampling lands, a CLI will be a
  separate module.
- **Public surface is small.** Four functions and four dataclasses —
  re-exported from `pyDOCK/__init__.py`.

## Extension points for sampling work

> **Update:** sampling is now implemented in `pyDOCK/sampling/` and verified
> end-to-end (see [`09-sampling-matching.md`](09-sampling-matching.md) and
> [`10-sampling-verification.md`](10-sampling-verification.md)). The sketches
> below are the original POC-era design notes; the shipped code follows them
> closely (a `MatchingSpheres` reader, an orientation search reusing
> `score_pose`/`score_atoms`, and an outer loop over transforms), so they remain
> a useful mental model. `09` is the authoritative reference for what was built.

The scoring kernel is the inner loop of sampling. Here's what plugs in
where.

### Matching spheres / orientation enumeration

Need a new reader for `matching_spheres.sph` (`disi_pages/Sphere
Matching.txt`). *(Shipped as `pyDOCK/grids/spheres.py` — it's a receptor
dockfile, so it sits with the grid readers, not in `sampling/`.)* Output:
per-sphere `(xyz, color)`. The sampler enumerates triplets of ligand atoms and
triplets of spheres, computes a least-squares rigid transform, and
applies it to all ligand atoms — producing a new `xyz` array to pass to
`score_pose`.

The transformed xyz can be passed directly to the existing `score_pose`
with no change to the scoring code. The wrap is just an outer loop:

```python
for transform in enumerate_orientations(spheres, ligand):
    xyz = apply(transform, ligand_atoms)
    sc = score_pose(xyz, lig, dockfiles)
    if sc.total < best.total:
        best = (transform, sc)
```

### Numba JIT — **done** (see `11`)

The sampling path is now Numba-compiled in `pyDOCK/sampling/_kernels.py`
(the scoring POC in `scoring.py` stays pure-NumPy). The predictions here held
up: frozen dataclasses had to be unpacked to raw arrays, `np.where`/`np.clip`
were rewritten as explicit branches/`min`/`max`, and the scoring path's speedup
was ~1000× (a fused scalar loop, not just 10× — the win is eliminating per-call
dispatch/allocation on tiny atom arrays). Full details, fidelity constraints, and
the profiling methodology are in
[`11-numba-acceleration.md`](11-numba-acceleration.md); the per-fix benchmark is
[`12-speed-benchmark.md`](12-speed-benchmark.md).

### Internal strain energy

`db2` Set records carry an `omega_energy` per conformer. Adding strain
to `score_pose` requires extending `Ligand` and the db2 reader to expose
per-conformer set membership.

### Bump map

Re-enable bump-map filtering by parsing the `vdw.bmp` hex bitmap and
adding a pre-score bump check: for each atom, look up the bit at its
grid position; if more than `bump_maximum` atoms hit set bits, reject the
pose before scoring. Cheap and short-circuits scoring on bad poses.

### Other components

`gist_scale`, receptor desolvation, receptor hydrophobic, flex-receptor
multi-grid combinations all stack additively (see `score_sets.f:381-389`)
and can be added as new helper functions in `scoring.py` returning extra
fields on `ScoreComponents`.

## Pointers

- All module paths in `pyDOCK/` above.
- DOCK 3.8: every cited `dock3/src/*.f`.
- DISI: see `disi_pages/DOCK Overview.txt` for the broader algorithm.
