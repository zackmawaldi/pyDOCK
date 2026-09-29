# 02 — Scoring math

This doc gives you the four scoring components — formulas, constants, sign
conventions — and walks through a worked example. After reading you should
be able to derive every number in a `##########` mol2 header from a pose's
xyz, the ligand's `db2`, and the dockfile grids.

## The total

For pyDOCK's POC (no GIST, no strain, no receptor desolvation, no flex):

```
E_total = E_es + E_vdw + E_polar + E_apolar
```

This is the same sum DOCK 3.8 computes at `dock3/src/score_sets.f:381-389`,
with the out-of-scope terms zero. Every component is a sum over ligand
atoms, evaluated by sampling a precomputed 3D grid at each atom's xyz via
trilinear interpolation (see `03-trilinear-precompute.md`).

## Electrostatic

```
E_es = 0.5924 · Σᵢ qᵢ · φ(rᵢ)
```

- `qᵢ` — atom partial charge from `db2` (column 6 of the `A` record, in
  units of `e`).
- `φ(rᵢ)` — DelPhi electrostatic potential at `rᵢ`, sampled from
  `trim.electrostatics.phi`. Units of `kT/e`.
- `0.5924` — kT→kcal/mol conversion at T=298 K. Hardcoded in
  `dock3/src/phiscore.f:111`:

  ```fortran
  chargesum = chargesum * 0.5924 !const to convert to kcal/mole
  ```

  The DelPhi grid stores `φ` in `kT/e`, so `q·φ` is in `kT`; multiplying by
  `RT = 0.5924 kcal/mol` at 298 K converts to kcal/mol.
- pyDOCK: `_phi_potential` and the `_KT_TO_KCAL` constant in
  `pyDOCK/scoring.py`.

## Van der Waals

```
E_vdw = Σᵢ √Aᵢ · A(rᵢ) − Σᵢ √Bᵢ · B(rᵢ)
```

- `A(r)`, `B(r)` — receptor-side vdW potential grids stored in `vdw.vdw`
  (one `aval` record, one `bval` record). They are the cube-summed
  repulsion (`r⁻¹²`) and dispersion (`r⁻⁶`) contributions from every
  receptor atom, evaluated on the grid.
- `√Aᵢ`, `√Bᵢ` — atom-type-specific Lennard-Jones coefficients from
  `vdw.parms.amb.mindock`, looked up by `vdwtype` (`db2` column 4, 1-indexed
  in Fortran). They are stored as square roots in the parms file so that
  per-pair LJ becomes `√A_i · √A_j` — DOCK precomputes the `√A_j`-weighted
  sum at every grid point so scoring only needs `√A_i · A(rᵢ)`.
- **Sign convention**: `vdwscore = asum − bsum` at
  `dock3/src/doall_conf.f:122`. The A term is repulsion (positive), the B
  term is dispersion (positive in the grid but attractive in energy, hence
  subtracted).
- pyDOCK: `_vdw_terms` and the `vdw = sum(sqrt_a·a_term) − sum(sqrt_b·b_term)` line in
  `pyDOCK/scoring.py:score_pose`.

## Ligand polar / apolar desolvation

```
E_polar  = − Σᵢ polsolvᵢ  · v(rᵢ)
E_apolar = − Σᵢ apolsolvᵢ · v(rᵢ)
```

- `polsolvᵢ`, `apolsolvᵢ` — per-atom polar and apolar solvation energies
  from `db2` (columns 7 and 8 of the `A` record). These are computed at
  ligand build time from the ligand's full Generalized-Born desolvation
  energy and are typically negative for solvated atoms.
- `v(rᵢ) ∈ [0, 1]` — *volume-occluded fraction* at `rᵢ`, sampled from
  `ligand.desolv.heavy` (or `ligand.desolv.hydrogen` if `vdwtype ∈ {6,7}`).
  `v = 1` means "this point is fully buried in the receptor → atom is fully
  desolvated at this position." `v = 0` means "fully solvent-exposed → no
  desolvation penalty." The grid is precomputed once per receptor.
- **Sign convention**: the minus sign converts solvation energy (negative)
  into desolvation penalty (positive). `dock3/src/solvation_score.f:50-90`.
  Verify on L93054: per-atom polsolv sums to −19.99 in db2; the
  partially-buried pose gives `v_avg ≈ 0.43`; `−(−19.99) · 0.43 ≈ +8.6`
  kcal/mol, matching the reported `Ligand Polar Desolv: +8.6316`.
- **Hydrogen branching**: `vdwtype = 6` (H on polar) and `vdwtype = 7`
  (H on C) use `ligand.desolv.hydrogen`, all others use the heavy grid.
  pyDOCK samples both and selects via `np.where` (`_occluded_frac` in `scoring.py`).
- **Clamp**: DOCK clamps `v` to `[0, 1]` after interpolation and warns if
  outside (`solvation_score.f:94-99`); pyDOCK uses `np.clip(val, 0.0, 1.0)`.

The theory underneath this is Mysinger & Shoichet 2010 (`literature/Rapid
Context-Dependent Ligand Desolvation in Molecular Docking - 2010.txt`):
instead of assuming every atom is fully desolvated (full desolvation,
`ldesolv=1`) or running an expensive PB calculation per pose
(`ldesolv=3` qnifft), precompute a cheap volume-occluded grid and scale
the ligand's full-desolvation energy by the occluded fraction.

## Worked example: L93054, first pose in `xreal_0/poses.mol2`

DOCK 3.8 wrote in the header:

```
##########        Electrostatic:           -15.144338
##########        Van der Waals:           -27.732300
##########  Ligand Polar Desolv:             8.631601
########## Ligand Apolar Desolv:            -3.228668
##########         Total Energy:           -37.473701
```

pyDOCK computes (`uv run dock_tests.py`):

```
es=-15.1444  vs=-27.7329  ps=+8.6316  as=-3.2287  tot=-37.4744
```

The 1e-4 drift on ES and 6e-4 on VDW is float32 precompute
accumulation. PS and AS are bit-exact at 4 sig figs. Sum:
`-15.1444 + -27.7329 + 8.6316 + -3.2287 = -37.4744`, vs DOCK's `-37.4737`
(2e-4 difference, dominated by the VDW drift). See `08-verification.md`
for the full error budget.

## Why these particular numbers

- **0.5924 kcal/mol = RT at 298 K** — comes from `R = 1.987e-3 kcal/(mol·K)`
  times 298.15 K = 0.5925; DOCK rounds to 0.5924.
- **The √A, √B trick** — Lennard-Jones combining rule for unlike pairs is
  `A_ij = √A_i · √A_j` (geometric mean). Storing per-atom square roots in
  the parms file and per-grid-point sums in the grid lets the runtime use
  one multiply per atom instead of summing over receptor atoms.
- **Volume occluded as a desolvation surrogate** — the more receptor volume
  near a ligand atom, the less waters can reach it; full desolvation is the
  `v=1` limit. Mysinger & Shoichet 2010 calibrated against PB and found
  this works for ranking.

## Pointers

- pyDOCK: `pyDOCK/scoring.py` (the whole file is ~100 lines).
- DOCK 3.8: `dock3/src/phiscore.f:42-113`, `chemscore.f:14-166`,
  `solvation_score.f:9-110`, `score_sets.f:381-389`, `doall_conf.f:122`.
- DISI: `disi_pages/Grid.txt` (energy scoring overview),
  `disi_pages/Ligand desolvation.txt`, `disi_pages/Solvgrid.txt`.
- Theory: Mysinger & Shoichet 2010 (`literature/Rapid Context-Dependent
  Ligand Desolvation in Molecular Docking - 2010.txt`).
- Next: `03-trilinear-precompute.md` for how `A(r)`, `B(r)`, `φ(r)`, `v(r)`
  are actually sampled at sub-grid-spacing resolution.
