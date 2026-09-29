# 07 — Gotchas

This is the concentrated list of every footgun encountered building the
pyDOCK POC. Each item gives the symptom, the root cause, and the fix
(with a citation back to the authoritative source). Read this when
something doesn't reproduce DOCK's numbers, or before extending a
file-format reader.

## File-format gotchas

### Phi file is big-endian Fortran sequential unformatted

**Symptom**: `read_phi` produces nonsense values; electrostatic
component is off by orders of magnitude.

**Cause**: DelPhi originated on big-endian Unix workstations
(SGI/HP) and the format never changed. Modern x86 reads it
as little-endian by default and gets garbage.

**Fix**: read with `>i4` record markers and `>f4` data
(`pyDOCK/_fortran_io.py`). Diagnostic: the first 4 bytes are
`00 00 00 14` → BE 20 → matches the 20-char toplabel `"now
starting phimap "`.

### Phi grid is Fortran column-major

**Symptom**: electrostatic component drifts by ~10 kcal/mol on every
pose; the error is correlated with axis orientation.

**Cause**: Fortran iterates the first index fastest. `phigrid(i,j,k)`
maps to `flat[i + nsize·j + nsize²·k]`.

**Fix**: `flat.reshape((nsize, nsize, nsize), order="F")`. Spot-check
by reading one corner from the raw bytes.

### Solv header is `(4(i4,2x),3(f8.3,1x))`, not `(4i4, 2x, 3(f8.3,1x))`

**Symptom**: parser raises `ValueError: invalid literal for int() with
base 10: '    '` on `int(header[4:8])`.

**Cause**: each `i4` is followed by 2 spaces, so the integer fields
occupy character columns `0..3`, `6..9`, `12..15`, `18..21` — not
`0..3`, `4..7`, etc.

**Fix**: index by 6-char strides (`pyDOCK/grids/solv.py`). Reference:
`dock3/src/grid_reader.f:988` defines `solhead = '(4(i4,2x),3(f8.3,1x))'`.

### Solv data is fixed-width `(13F6.3)`, do not whitespace-split

**Symptom**: parsing succeeds on positive values but breaks on lines
with negative `-1.000` entries.

**Cause**: F6.3 negative values use the leading sign slot, so adjacent
negatives like `-1.000-1.000` have no space between them.

**Fix**: slice each line by 6-char columns: `line[c*6:(c+1)*6]`. See
`pyDOCK/grids/solv.py:_read_one_solv`.

### Solv coordinate transform is sign-flipped

**Symptom**: solv components are correct in magnitude but consistently
wrong-signed or off-grid.

**Cause**: solv uses `sl = smax - xyz · sperang`, not the usual
`(xyz - origin) · scale`. `sperang` is an *integer* in the file.

**Fix**: `pyDOCK/scoring.py:_occluded_frac`. Reference:
`dock3/src/solvation_score.f:60-62`.

### VDW outside-grid clamp is exactly `0.999999`

**Symptom**: vdW component drifts on poses that have atoms near or
outside the grid boundary; differs from DOCK 3.8 by a small but
non-vanishing amount.

**Cause**: DOCK clamps the integer index to `[0, gp-2]` *and* the
fractional position to exactly `[0.0, 0.999999]` (not `1.0`). A
fraction of `1.0` would land on the next-cube origin, which is outside
the populated precompute range.

**Fix**: `pyDOCK/scoring.py:_vdw_terms` uses `0.999999`. Reference:
`dock3/src/chemscore.f:81-118`.

### VDW 1D index drops Fortran's `+1`

**Symptom**: vdW component is off by a constant factor or selects the
neighboring cube; first/last atom may also segfault on edge cases.

**Cause**: Fortran's flat indexing formula is `gp(1)*gp(2)*nz +
gp(1)*ny + nx + 1` (1-based). The `+1` is for Fortran's
1-based arrays; Python is 0-based.

**Fix**: `idx = gp[0]*gp[1]*n[:,2] + gp[0]*n[:,1] + n[:,0]` —
no `+1`. See `pyDOCK/scoring.py:_vdw_terms`. Reference:
`dock3/src/chemscore.f:121-122`.

### VDW bump-map body is ignored

**Symptom**: nothing wrong, but a contributor might assume the bitmap
needs parsing.

**Cause**: `bump_maximum = 100` in the test INDOCK effectively disables
bump filtering, so the bitmap body is never consulted during scoring.

**Fix**: parse only the bmp header (`(A17)` + `(4F8.3, 3I4)`). If bump
filtering is re-enabled (e.g. a new INDOCK with `bump_maximum = 1`),
extend `pyDOCK/grids/vdw.py` to read the hex bitmap.

### VDW params are 1-indexed in db2; store 0-indexed in NumPy

**Symptom**: every atom gets the wrong LJ coefficient; vdW component is
systematically wrong.

**Cause**: `vdwtype` in db2 is 1-based (Fortran convention). NumPy
arrays are 0-based.

**Fix**: `sqrt_a[lig.vdwtype - 1]`. See `pyDOCK/scoring.py:score_pose`.

## Scoring-math gotchas

### kT→kcal/mol constant is 0.5924

**Symptom**: electrostatic component is off by a constant factor of
1.687 (`= 1 / 0.5924`).

**Cause**: DelPhi stores `φ` in `kT/e`. Multiplying by RT at 298 K
converts to kcal/mol.

**Fix**: hardcode `_KT_TO_KCAL = 0.5924`. Reference:
`dock3/src/phiscore.f:111`.

### VDW score sign is `Σ√A·a_term − Σ√B·b_term`

**Symptom**: vdW component has the right magnitude but wrong sign.

**Cause**: `aval` and `bval` grids both store positive values (the
repulsion-side and dispersion-side sums of `√A` and `√B` from receptor
atoms, sampled on the grid). The energy contribution from the
dispersion side is *attractive*, so it must be subtracted.

**Fix**: `vdw = float(np.sum(sqrt_a*a_term) - np.sum(sqrt_b*b_term))` in
`pyDOCK/scoring.py`. Reference: `dock3/src/doall_conf.f:122`.

### Solv score sign: negate per-atom solvation to get desolvation penalty

**Symptom**: polar desolvation has the right magnitude but wrong sign
(usually swapping +8 for -8).

**Cause**: per-atom `polsolv` in db2 is the *solvation* energy — usually
negative for polar atoms (favorable solvation). The energy *penalty* of
removing that solvation is the *negation* of that, weighted by how
desolvated the atom actually is in this pose.

**Fix**: `polar_desolv = -float(np.sum(lig.polsolv * occluded))`. Reference:
`dock3/src/solvation_score.f:50-99`. Verify on L93054: db2 sums
`polsolv = -19.99`, pose-avg `v = 0.43`, `−(−19.99)·0.43 ≈ +8.6`,
matches reported `Ligand Polar Desolv: +8.6316`.

### Hydrogen branching uses `vdwtype ∈ {6, 7}`

**Symptom**: polar desolvation is fine for non-hydrogen atoms but
hydrogens contribute the wrong amount.

**Cause**: type 6 is "H on polar atom" and type 7 is "H on C" in
`vdw.parms.amb.mindock`. DOCK samples the alternative
`ligand.desolv.hydrogen` grid for these.

**Fix**: sample *both* grids, then `np.where(is_hydrogen, val_h, val_heavy)`
where `is_hydrogen = (vdwtype == 6) | (vdwtype == 7)`. Branchless gather is
faster than `if` per atom. See `pyDOCK/scoring.py:_occluded_frac`. Reference:
`dock3/src/solvation_score.f:71-72`.

### Solv `volocl` must be clamped to `[0, 1]`

**Symptom**: small per-pose drift; warnings in DOCK's log about
"volocl > 1.0".

**Cause**: trilinear interpolation can produce values slightly outside
the `[0, 1]` range at cube edges; DOCK warns and clamps.

**Fix**: `np.clip(val, 0.0, 1.0)`. Reference:
`dock3/src/solvation_score.f:94-99`.

## Indexing gotchas

### Phi precompute table is built for Fortran index 1..nsize-1

**Symptom**: electrostatic component is off by exactly one grid cell,
typically a small per-pose drift but the wrong shape across the cube.

**Cause**: DOCK's precompute loop runs `nx = 1, nsize-1`, so the table
entry `phimap_precomp(:, nx, ny, nz)` corresponds to the cube starting
at the *1-based* corner index `(nx, ny, nz)`.

**Fix**: in pyDOCK, store the precompute as shape `(nsize-1)³ × 8` and
index by `n - 1` where `n = floor(xn)` is the 0-based-equivalent. See
`pyDOCK/scoring.py:_phi_potential`.

### Don't bake the index shift into the coordinate transform

**Symptom**: half-cube errors that look like sub-pixel mis-sampling.

**Cause**: trying to "absorb" the `n-1` shift by adjusting `goff` (or
vice versa) is easy to get wrong because the shift only applies to the
*lookup*, not to the fractional part of the position.

**Fix**: pick one convention per grid family and never mix. pyDOCK uses
`n-1` for phi, drops Fortran's `+1` for vdW, and uses unshifted indices
for solv.

## Ligand-file gotchas

### `db2` files can stack multiple protomer entries

**Symptom**: `Ligand.atom_name` has 147 entries but the pose has 49;
the per-pose `assert (lig.atom_name == pose.atom_name).all()` raises.

**Cause**: one `.db2` file can contain multiple complete molecule
entries, each with its own M1..M5 + A/B/X/R/C/S/D records. Typical use:
different protonation states or tautomers.

**Fix**: `read_db2(path)` returns each stacked entry as its own `Ligand` in a
`list` (splitting on the `E` / next-M1 boundary), so every entry has its own
atom set — index or iterate to the one matching the pose (`read_db2(path)[0]`
for the first). See `pyDOCK/ligand/db2.py`. M1 vs M2..M5 detection: M1's second
token is the zincname (starts with an alpha character); M2's is a signed numeric
charge.

### `db2` selection per pose must use the `Ligand Source File:` line

**Symptom**: scoring fails atom-order assertion on some poses; the
pose's atom layout doesn't match the loaded db2.

**Cause**: DOCK picks a specific protomer at sampling time; the chosen
filename is written into the mol2 `##########` block as `Ligand Source
File:`. The basename varies per pose because the same molecule might
appear with `.0.N.` and `.1.N.` (or `.0.P.`, etc.) suffixes in different
poses.

**Fix**: `Path(pose.reported["Ligand Source File"]).name` gives the
basename to load. See `dock_tests.py:_get_ligand`.

### `db2` ↔ `mol2` atom ordering must match — assert it

**Symptom**: every component score is off by a consistent amount on a
single pose, often more than one component at once.

**Cause**: the wrong atom got paired with the wrong charge / vdwtype /
polsolv. By construction DOCK emits both files with the same atom
order, but a typo in a new test set could break this.

**Fix**: one-line assertion per pose: `assert (lig.atom_name ==
pose.atom_name).all()`. Cheap and catches an entire class of bugs.

## Pointers

- Per-item citations above. The complete list of authoritative sources
  is in `README.md` "References" and `docs/README.md` "Citation
  conventions."
- Most fixes are visible in `pyDOCK/grids/`, `pyDOCK/ligand/`, and
  `pyDOCK/scoring.py`.
