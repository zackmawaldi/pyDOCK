# 16 — DOCK3.8 Fortran ↔ pyDOCK name glossary

pyDOCK began as a line-for-line port of UCSF DOCK 3.8, so its variables once carried
the Fortran's cryptic names. Those were renamed for readability (see the git history
of the `readability-cleanup` branch). This glossary is the cross-reference: given a
name in the `dock3/src/*.f` sources (or an old pyDOCK identifier), find the current
pyDOCK name and what it means — and vice-versa.

Conventions the rename followed:
- **OUTDOCK / mol2 output vocabulary is kept** (`setnum`, `matchnum`, `matched`,
  `nscored`/`numscored`, `tStrain`/`mStrain`, `OXR`/`OXS`) — these are output-column and
  file-format labels, not internal variables.
- **INDOCK keyword strings are unchanged** (`bump_maximum`, `number_save`, …) so existing
  INDOCK files still parse; only the `DockParams` *attribute* names changed.
- **Standard numerical shorthand is kept** (Jacobi `sig`/`gam`, Cardano/SVD intermediates,
  Nelder–Mead trig) and explained in docstrings rather than renamed.
- `—` in the Fortran column = a pyDOCK-invented construct with no direct Fortran analog
  (mostly the hoisted, position-aligned score tables and folded grid affines).

## The recurring families (learn these five and most of the code reads itself)

| concept | dock3 Fortran | pyDOCK |
|---|---|---|
| the four energy components | `eleceel` / `vdwscore` / `solvp` / `solva` | `elec` / `vdw` / `polar_desolv` / `apolar_desolv` (array prefixes: `sv_elec`, `c_vdw`, `set_polar`, …) |
| the rigid-body transform | `coml` / `comr` / `rot` | `lig_center` / `rec_center` / `rotation` (clique centroids + rotation) |
| matched sphere coords | `xos` / `xor` (a.k.a. mol2 `OXS`/`OXR`) | `matched_lig_spheres` / `matched_rec_spheres` |
| grid point density (points/Å) | `phiscale` / `invgrid` / `sperang` | `pts_per_angstrom` (unified across phi/vdw/solv) |
| position-aligned score tables | — (inline lookups in DOCK) | `pos_charge` / `pos_polar` / `pos_apolar` / `pos_sqrt_a` / `pos_sqrt_b` / `pos_use_hydrogen` |

## Scoring — `scoring.py` (phiscore.f / chemscore.f / solvation_score.f / score_min.f)

| dock3 Fortran | pyDOCK | meaning |
|---|---|---|
| `eleceel` | `elec` | electrostatic energy (kcal/mol) |
| `vdwscore` | `vdw` | van der Waals score (A − B) |
| `solvp` / `solva` | `polar_desolv` / `apolar_desolv` | ligand polar / apolar desolvation |
| `a1..a8` | `a1..a8` (kept) | the 8 trilinear polynomial coefficients |
| `xn` | `grid_coord` | real coord mapped into grid-index space |
| `nx`/`ny`/`nz`, `xgr`/`ygr`/`zgr` | `cell`, `frac` | integer cell index / fractional remainder |
| `apt` / `bpt` | `a_term` / `b_term` | vdW A-term (repulsion) / B-term (attraction) |
| `sra` / `srb` | `sqrt_a` / `sqrt_b` | sqrt(A) / sqrt(B) well-depth params per vdW type |
| `volocl` | `_occluded_frac` (fn), `occluded` (var) | receptor volume-occluded fraction v∈[0,1] |
| — | `_vdw_terms` | pyDOCK name for the vdW A/B interpolation helper |

## Grids — `grids/{phi,vdw,solv}.py` (grid_reader.f)

| dock3 Fortran | pyDOCK | meaning |
|---|---|---|
| `phiscale` (phi) / `invgrid` (vdw) / `sperang` (solv) | `pts_per_angstrom` | grid points per Å |
| `grddiv` | `spacing` | Å per grid point (vdW) |
| `oldmid` | `center` | phi grid real-space center |
| `offset` | `origin` | vdW grid real-space min corner |
| `smax` | `max_corner` | solv grid real-space max corner |
| `goff` | `index_offset` | phi grid index offset `(grid_size+1)/2` |
| `nsize` | `grid_size` | phi grid points per axis |
| `grdpts` | `n_points` | vdW grid points per axis |
| `scadif` | `n_points_minus_1` | solv grid dimension − 1 per axis |
| `toplabel`/`botlabel` | `top_label`/`bot_label` | DelPhi marker records (discarded) |
| `abval_precomp` | `ab_precomp` | interleaved A+B trilinear coeffs |
| `phimap_precomp` / `solgrd_precomp` / `hsolgrd_precomp` | `precomp` / `heavy_precomp` / `hydrogen_precomp` | precomputed coefficient cubes |

## Sampling driver + tables — `sampling/dock.py`, `_tables.py`

| dock3 Fortran | pyDOCK | meaning |
|---|---|---|
| `coml` / `comr` / `rot` | `lig_center` / `rec_center` / `rotation` | transform centroids + rotation (DockedPose + locals) |
| `xor` / `xos` | `matched_rec_spheres` / `matched_lig_spheres` | matched receptor / ligand spheres (mol2 OXR/OXS) |
| `nmatch` | `n_orientations` | number of orientations generated (OUTDOCK `matched`) |
| `numscored` | `numscored` (kept) | conformers scored (OUTDOCK `nscored`) |
| `setnum` / `matchnum` | `setnum` / `matchnum` (kept) | OUTDOCK set / orientation indices |
| `allminlimits` / `allmaxlimits` | `box_min` / `box_max` | scoring-box corners |
| — | `pos_charge`/`pos_polar`/`pos_apolar`/`pos_sqrt_a`/`pos_sqrt_b`/`pos_use_hydrogen` | position-aligned score tables (hoisted per ligand) |
| — | `phi_affine` / `vdw_affine` | folded grid affine constants (`index_offset − center·scale`, `−origin·scale`) |
| — | `vdw_xn_max` | per-axis `xn` ceiling for the fused vdW clamp |

## DockParams — `sampling/params.py` (dokw.f / setdef.f / optionstype.f)

`DockParams` attributes are aligned to their INDOCK keyword where one exists (the keyword
strings themselves are unchanged).

| dock3 Fortran / old | pyDOCK attribute | INDOCK keyword |
|---|---|---|
| `dislim` / `disstep` / `dismax` | `distance_tol` / `distance_step` / `distance_max` | `distance_tolerance` / `distance_step` / `distance_maximum` |
| `matchgoal` | `match_goal` | `match_goal` |
| `minnodes` / `maxnodes` | `min_nodes` / `max_nodes` | `nodes_minimum` / `nodes_maximum` |
| `cmatch` | `chemical_matching` | `chemical_matching` |
| `bmpvdw` / `bmpvdwrigid` / `bmptotal` | `bump_max` / `bump_rigid` / `mol2_score_max` | `bump_maximum` / `bump_rigid` / `mol2_score_maximum` |
| `escale` / `vscale` / `solvscale` | `elec_scale` / `vdw_scale` / `desolv_scale` | `electrostatic_scale` / `vdw_scale` / `ligand_desolv_scale` |
| `natmin` / `natmax` | `atom_min` / `atom_max` | `atom_minimum` / `atom_maximum` |
| `nsav` | `number_save` | `number_save` |
| `per_atom_scores` | `per_atom_scores` | `per_atom_scores` |
| `sim_itmax` | `sim_max_iter` | `sim_itmax` |
| `sim_trnstep` / `sim_rotstep` | `sim_translation_step` / `sim_rotation_step` | `sim_trnstep` / `sim_rotstep` |
| `sim_cnvrge` / `sim_need_to_restart` | `sim_converge_tol` / `sim_restart_threshold` | `sim_cnvrge` / `sim_need_to_restart` |

## Clique matcher — `sampling/match.py`, `_kernels.py` (orient.f / sphsfromdists.f / combinematches.f / …)

| dock3 Fortran | pyDOCK | meaning |
|---|---|---|
| `disl` / `disr` | `lig_dists` / `rec_dists` | ligand / receptor distance matrices |
| `sphmatches` | `candidate_pairs` | admissible sphere-pair adjacency list |
| `sphpairs` | `clique_nodes` | chosen clique node pairs |
| `places` | `dfs_cursor` | DFS per-depth candidate cursor |
| `wrtnod` | `n_store_nodes` | number of clique nodes to store |
| `nodetotal` | `n_nodes` | nodes in the clique |
| `matchcount` | `n_pairs` | admissible pairs from a seed |
| `curdislim` | `current_tol` | current (growing) distance tolerance |
| `centrl` / `centrr` (`ligstart`/`recstart`) | `seed_lig` / `seed_rec` | central seed sphere lig / rec |
| `x0` / `x1`, `cg0` / `cg1`, `aa` | `fixed_pts`/`moving_pts`, `fixed_center`/`moving_center`, `corr` | orient.f least-squares fit inputs |
| `maxpts` / `maxctr` | `MAX_SPHERES` / `MAX_NODES` | matcher radices |
| `cap` | `orient_buffer_size` | orientation output-buffer size |
| `sig` / `gam` / `sig`-sweep | `sig` / `gam` (kept) | Jacobi plane-rotation intermediates (documented) |

## Minimizer — `sampling/minimize.py`, `_kernels.py` (dockmin_sim.f / sim_simplex.f / euler2rot.f)

| dock3 Fortran | pyDOCK | meaning |
|---|---|---|
| `simplx` | `simplex` | Nelder–Mead simplex vertex matrix |
| `pbar` | `centroid` | reflection centroid |
| `pr` / `prr` | `reflected` / `expanded` | reflected / expanded trial points |
| `ypr` / `yprr` | `e_reflected` / `e_expanded` | their energies |
| `y` | `energies` | per-vertex energies |
| `ilo` / `ihi` / `inhi` | `i_low` / `i_high` / `i_next_high` | lowest / highest / next-highest vertex |
| `v` (final) | `best_delta` | final optimal 6-DOF delta |
| `comrab` / `rotab` | `rec_center_base` / `rotation_base` | base-pose receptor centroid / rotation |
| `rephi`/`rethet`/`repsi` | `phi_rad`/`theta_rad`/`psi_rad` | ZXZ Euler angles in radians |
| `sim_itmax` etc. (kernel params) | `max_iter`, `rot_step`, `trn_step`, `converge_tol`, `restart_threshold` | unpacked simplex knobs |
| `alpha`/`beta`/`gamma` | `_NM_ALPHA`/`_NM_BETA`/`_NM_GAMMA` (kept) | Nelder–Mead reflection/contraction/expansion coeffs |

## Ligand I/O — `ligand/db2.py`, `ligand/mol2.py`

| dock3 Fortran | pyDOCK | meaning |
|---|---|---|
| `refcod` | `refcode` | molecule name / zinc code |
| `protcod` | `protonation` | protonation code |
| `molname` | `long_name` | molecule long name |
| `tcorr` / `tcolor` | `match_xyz` / `match_color` | rigid-fragment match spheres + colors |
| `set_total_strain` / `set_max_strain` | `set_total_strain` / `set_max_strain` | per-set torsional strain (tStrain/mStrain) |
| `Aw` edit descriptor | `_right_justify` / `_char_field` | Fortran fixed-format field emulation (mol2write.f) |
| MOL2F / MOL2I / MOL2X3 | `_fmt_float` / `_fmt_int` / `_fmt_xyz` | mol2 field formatters |

> **Note on the `pos_*` tables and folded affines:** these have no Fortran counterpart —
> DOCK performs the `coord → atom → property` and `vdwtype → sqrt_a/sqrt_b` lookups inline in
> its scoring loops. pyDOCK hoists them into flat, position-aligned arrays built once per
> ligand (`_tables.build_score_tables`), which is what lets the `@njit` kernels stay
> allocation-free. See `docs/06-pydock-architecture.md` and `docs/11-numba-acceleration.md`.
