# 04 — Dockfile grid file formats

This doc gives you, for every file pyDOCK reads from the `dockfiles/`
directory, the exact byte/column layout, the meaning of each field, and a
representative hex or text snippet. After reading you should be able to
write a parser from scratch — pyDOCK's parsers in `pyDOCK/grids/` are
direct translations.

The reference implementation for every reader here is
`dock3/src/grid_reader.f`. The DISI overview is
`disi_pages/Chemgrid.txt` (vdW) and `disi_pages/Ligand desolvation.txt`
+ `disi_pages/Solvgrid.txt` (solv).

## Electrostatic: `trim.electrostatics.phi` + `phi.size`

Format: **big-endian Fortran sequential unformatted** (DelPhi legacy). Each
record on disk is `[4-byte BE length] [payload] [4-byte BE length]`. The
`trim` prefix means DelPhi's original 65³ or 81³ grid has been cropped to
the binding pocket.

### `phi.size` (ASCII)

A single line with the cubic edge length `nsize`. In our test set:

```
75
```

The grid is `nsize³` floats. With `nsize = 75` that's 421,875 floats =
1,687,500 bytes for the data record.

### `trim.electrostatics.phi` (5 records, BE Fortran unformatted)

| # | Length (bytes) | Type        | Content |
| - | -------------- | ----------- | ------- |
| 1 | 20             | `char[20]`  | toplabel: `"now starting phimap "` |
| 2 | 70             | `char[70]`  | head(10) + title(60) |
| 3 | `4·nsize³`     | `float32[]` | phi values, Fortran column-major |
| 4 | 16             | `char[16]`  | botlabel |
| 5 | 16             | `float32[4]`| `phiscale, oldmid(1..3)` |

`phiscale` is grid points per ångström. `oldmid` is the real-space center
of the cube in ångströms. The world→grid transform is:

```
xn = (xyz - oldmid) · phiscale + (nsize+1)/2
```

The `(nsize+1)/2` term is the goff (grid offset) that puts the grid center
at index `(nsize+1)/2` in Fortran 1-based indexing.

### Diagnostic: byte-order check

The first four bytes of the file are the BE record marker for the
20-byte toplabel:

```
$ xxd trim.electrostatics.phi | head -1
00000000: 0000 0014 6e6f 7720 7374 6172 7469 6e67  ....now starting
```

`0000 0014` = 20 in big-endian. Any other value (and especially `1400
0000`) means the file is little-endian or not Fortran sequential — fail
fast.

### Implementation

pyDOCK: `pyDOCK/grids/phi.py:read_phi`. Uses
`pyDOCK/_fortran_io.py:read_fortran_record` to handle record markers.
Reference: `dock3/src/grid_reader.f:621-741`.

## Van der Waals: `vdw.bmp`, `vdw.vdw`, `vdw.parms.amb.mindock`

Three files, all used together:

- `vdw.bmp` — ASCII header + bitmap body (bitmap ignored in POC).
- `vdw.vdw` — BE Fortran unformatted, two `ngrd`-length float records
  (`aval`, `bval`).
- `vdw.parms.amb.mindock` — ASCII, AMBER-derived per-atom-type LJ
  coefficients.

### `vdw.bmp`

Line 1, `(A17)`:
```
bump map         
```

Line 2, `(4F8.3, 3I4)`:
```
   0.200 109.672 105.902  66.860 135 146 168
```

Fields: `grddiv` (Å per grid point), `offset(1..3)` (real-space origin of
the grid in ångströms), `grdpts(1..3)` (grid dimensions). Our test grid
is 135 × 146 × 168 = 3,311,280 grid points at 0.2 Å spacing.

Lines 3+ are a hex-packed bitmap (one bit per grid point, 1 = "this point
is inside a receptor bump sphere"). pyDOCK skips this body because
`bump_maximum = 100` in our test INDOCK effectively disables bump
filtering. The world→grid transform is:

```
xn = (xyz - offset) / grddiv         # (= xyz - offset) · (1/grddiv) in code
```

pyDOCK: `pyDOCK/grids/vdw.py:_read_bmp_header`.
Reference: `dock3/src/grid_reader.f:745-944`.

### `vdw.vdw`

BE Fortran unformatted. Two records of `ngrd = grdpts[0]*grdpts[1]*grdpts[2]`
float32 each:

| # | Length (bytes) | Type        | Content |
| - | -------------- | ----------- | ------- |
| 1 | `4·ngrd`       | `float32[]` | `aval` (Lennard-Jones A grid)   |
| 2 | `4·ngrd`       | `float32[]` | `bval` (Lennard-Jones B grid)   |

Both arrays are stored in the same column-major Fortran order as `phigrid`:
`val[ix, iy, iz] ↔ flat[ix + gx·iy + gx·gy·iz]`. The runtime indexing
formula is `idx = gx·gy·iz + gx·iy + ix + 1` (`chemscore.f:121-122`); pyDOCK
drops the `+1`.

If the leading record marker doesn't equal `4·ngrd`, fail loudly — this is
the empirical byte-order/layout sanity check.

pyDOCK: `pyDOCK/grids/vdw.py:read_vdw`.

### `vdw.parms.amb.mindock` (ASCII)

Format `(10x, F8.2, 5x, F8.2)` per non-comment line (`dock3/src/readvw.f:34`).
Comments start with `!`. Row index (counting non-comment lines, 1-based) is
the AMBER vdw type. The two floats are `√A_ii` and `√B_ii`. Sample:

```
!  Use this vdw parameter file when using minimization, either within dock
!  or with a post-dock minimizer (dockmin_dfp, dockmin_sim)
!
!  AMBER-based van der Waals parameters (see vdwinfo)
   1        888.79        24.81    sp2 and sp C
   2       1586.37        35.05    CH3 (united atom)
   ...
   6          0.37         0.31    H on polar atom
   7         85.37         4.13    H on C
```

There are 26 types. **Types 6 and 7 are hydrogens** — this is the
boolean test that selects between the heavy and hydrogen solvation grids
during scoring (see `02-scoring-math.md`).

The square roots are stored because the LJ combining rule is geometric:
`A_ij = √A_ii · √A_jj`. The receptor's `√A_jj`-weighted sum is already
baked into the `aval` grid, so per-atom scoring only needs `√A_ii ·
A(rᵢ)`.

pyDOCK: `pyDOCK/grids/vdw.py:read_vdw_params`. Stored 0-indexed; runtime
looks up with `vdwtype - 1` to convert from the db2's Fortran 1-indexed
type.

## Ligand desolvation: `ligand.desolv.heavy`, `ligand.desolv.hydrogen`

Both files are **ASCII** with identical format. Header line, then a data
block.

### Header, format `(4(i4,2x), 3(f8.3,1x))`

This is **four `i4` fields each followed by 2 spaces** — not a contiguous
`4i4`. The distinction matters; the contiguous interpretation fails
because columns 4-5 are spaces, not the leading digits of the next int.

Sample header from our test grid:

```
  53    57    66     2   272.804  269.652  200.188
```

Field layout (0-indexed character positions):

| Field    | Cols  | Value example |
| -------- | ----- | ------------- |
| scadif(1) | 0-3   | `53`          |
| scadif(2) | 6-9   | `57`          |
| scadif(3) | 12-15 | `66`          |
| sperang   | 18-21 | `2` (integer points per Å) |
| smax(1)   | 24-31 | `272.804`     |
| smax(2)   | 33-40 | `269.652`     |
| smax(3)   | 42-49 | `200.188`     |

The grid spans `0..scadif[d]` *inclusive* on each axis, so it has
`scadif[d]+1` points along axis `d`.

The world→grid transform is **sign-flipped**:

```
sl = smax - xyz · sperang
```

`sperang` is an integer (`2` in our test); `smax` is a 3-vector.

### Data, format `(13F6.3)`

Fixed-width 6 chars per value, 13 per line, terminated by the line that
fills out the last `k` in the inner loop. Iteration order (Fortran):

```fortran
do i = 0, scadif(1)
  do j = 0, scadif(2)
    do k = 0, scadif(3), 13
      read line of 13 (or fewer at end-of-row) F6.3 values
```

The slice-by-6-chars detail matters because the values can be negative
(`-1.000`), which collide on whitespace tokenization:

```
 0.262 0.255 0.243 ... -1.000-1.000-1.000  ← no space between negatives
```

pyDOCK's parser slices each line as `line[c*6:(c+1)*6]`.

### Heavy vs hydrogen

`ligand.desolv.heavy` is the volume-occluded fraction grid sampled by every
non-hydrogen ligand atom. `ligand.desolv.hydrogen` is an alternative grid
sampled by hydrogen atoms (`vdwtype ∈ {6, 7}`). The hydrogen grid is
optional; if missing, pyDOCK fills it with zeros and treats hydrogens as
fully solvated. In our test set both files exist and have identical
`scadif`, `sperang`, `smax`. pyDOCK asserts this on load.

pyDOCK: `pyDOCK/grids/solv.py:read_solv`.
Reference: `dock3/src/grid_reader.f:954-1135`.

## Bundling: `Dockfiles`

`pyDOCK.grids.load_dockfiles(dockfiles_dir)` loads a whole `dockfiles/`
directory into one frozen `Dockfiles(phi, vdw, vdw_params, solv,
matching_spheres)` dataclass — the four grid families above **plus** the
`matching_spheres.sph` cluster the orientation search matches against
(reader in `grids/spheres.py`, a receptor dockfile alongside the grids; see
[`09`](09-sampling-matching.md)). It is the one entry point most users need.

Each file is resolved by a **glob of its default name** (e.g.
`trim.electrostatics.phi*`, `vdw.bmp*`, `matching_spheres.sph*`), so both the
plain name and an index-suffixed copy (`vdw.bmp_1`, as bundled BBs dockfiles
carry) resolve with no arguments — the first match, sorted, is used. Pass any
keyword (`vdw_bmp=`, `matching_spheres=`, …) to point at a differently-named
file, or a name without a wildcard to use it verbatim. The hydrogen desolvation
grid is optional: a missing `ligand.desolv.hydrogen*` just disables that branch.
`load_dockfiles` prints the resolved paths (silence with `verbose=False`), and
`print(dockfiles)` summarizes the loaded bundle.

`matching_spheres` stays `None` when a `Dockfiles` is built from grids alone
(scoring needs no spheres); `dock_ligand` reads it, `score_pose` does not.

## Pointers

- pyDOCK: `pyDOCK/grids/phi.py`, `vdw.py`, `solv.py`,
  `pyDOCK/_fortran_io.py`.
- DOCK 3.8: `dock3/src/grid_reader.f` (whole file).
- DISI: `disi_pages/Chemgrid.txt`, `disi_pages/Delphi electrostatics.txt`,
  `disi_pages/Solvgrid.txt`, `disi_pages/Ligand desolvation.txt`.
