# 17. SymDOCK: docking into a symmetric stack

Smith, Knight, Kormos, Pepe, Kunach, Diamond, Shahmoradian, Irwin, DeGrado, Shoichet.
*Docking for Molecules That Bind in a Symmetric Stack with SymDOCK.*
J. Chem. Inf. Model. **2024**, 64, 425−434. DOI 10.1021/acs.jcim.3c01749.

Ligands bound to an amyloid fibril — or, as in the reference case here, across a C2 dimer
interface — stack one per protein monomer and follow the protein's own symmetry. They touch the
protein very little (GTP-1 makes a single hydrogen bond to Lys353) and interact mostly with
copies of themselves, yet bind at 11 nM. DOCK assumes 1:1 stoichiometry and cannot express that.

SymDOCK changes nothing about sampling or the protein grids. For each candidate pose it applies
one fixed affine operator to make the neighbouring copy, throws the pose away if the two copies
clash, and otherwise adds the ligand–ligand van der Waals energy to the score. Because every site
in the stack is equivalent, the protein terms only ever have to be computed for one monomer,
which is what keeps the cost near baseline.

## The operator

`dockfiles/affine_transformation.txt`, read by `grids/symmetry.py` (`read_affine`) exactly as
`symdock/src/open_files.f:42-60` does: four whitespace-separated lines, order-independent, keyed
on four literal tags, any other tag fatal.

```
rot_mat_row_1    -1.001    0.001    0.001
rot_mat_row_2     0.001   -1.001    0.000
rot_mat_row_3     0.001    0.000    1.000
transl_vec        300.3    300.2   -0.181
```

The three rows fill the matrix **row by row**; it is applied as `x' = R @ x + t` to coordinates
already in the receptor frame.

**The operator is used raw.** The example above is a real one: its diagonal is −1.001, not −1,
and its determinant is 1.002. DOCK does a plain `matmul` with no normalization, and so does
pyDOCK. Re-orthonormalizing (say by round-tripping through `scipy.spatial.transform.Rotation`)
would take a 0.1% scale out of a ~300 Å translation and move the image by ~0.3 Å. The file is
parsed through `float32` before widening, because DOCK reads it into `real`.

`load_dockfiles` picks the file up by name, like every other dock file, into
`Dockfiles.symmetry`. No operator, no SymDOCK — docking is plain DOCK 3.8.

## The term

For each conformer **set** of each match (`_kernels._sym_vdw_set`, from
`symdock/src/check_set_sym.f`), with the set's atoms transformed into the receptor frame as `x`:

```
E_ll = Σ_i Σ_j [ √(A_i A_j) / r_ij¹²  −  √(B_i B_j) / r_ij⁶ ],   r_ij = | x_i − (R·x_j + t) |
```

`√A` and `√B` are the per-type `sra`/`srb` DOCK already loads from `vdw.parms.amb.mindock` — the
same AMBER united-atom parameters as the protein–ligand vdW grid — combined geometrically by
multiplication, not Lorentz-Berthelot. The sum enters the total as
`scale_lig_lig_vdw * E_ll`.

Two filters reject the set outright, both before any grid scoring:

| | |
|---|---|
| `r_ij < sym_dist_thresh` for any pair | the copies clash (the paper's 2.0 Å) |
| `E_ll > max_lig_lig_vdw`, **unscaled** | the stack is not favourable (0.0 in the reference INDOCK) |

A molecule whose every set is rejected is reported `symmetry_fail`.

Three things that look like optimizations and are not:

- **The sum is over every ordered pair**, `i == j` included — an atom interacting with its own
  image is a real term — and it is **not halvable**. `R` is not an involution (det 1.002), so
  `f(i, R·x_j + t) ≠ f(j, R·x_i + t)`.
- **There is no early exit on `max_lig_lig_vdw`.** The `−B/r⁶` terms are negative, so a running
  sum can cross the ceiling and come back under it.
- **Only one mate.** Not the inverse operator, not an n-mer. For a C2 interface that is the whole
  contact; for a fibril it is the one pair the paper counts.

There is no Coulomb, desolvation or internal term between copies.

## INDOCK

| keyword | default | |
|---|---|---|
| `sym_affine_file` | — | recorded only; pyDOCK finds the operator by name. Setting it with no operator in the dock files is an error, so a SymDOCK INDOCK can never quietly score as plain DOCK. |
| `sym_dist_thresh` | 2.0 | clash cutoff, Å |
| `max_lig_lig_vdw` | 0.0 | ceiling on the unscaled term |
| `scale_lig_lig_vdw` | 1.0 | weight in Total |
| `minimize_sym` | no | **pyDOCK extension**; see below |
| `sym_write_pair` | no | **pyDOCK extension**; write the pair, not the monomer, to mol2 |

The symdock fork gives the first four no defaults at all — `setdef.f` has no entry, so an INDOCK
that omits one gets whatever an uninitialized `real` held. pyDOCK uses the paper's values, which
the reference INDOCK also sets.

## Where it sits in the loop

DOCK tests clash, then strain, then symmetry, and only then scores the set's conformers against
the grids (`score_sets.f:289-313`). pyDOCK scores each conformer once per match and reuses it
across sets, so it folds the symmetry test into the walk that marks which sets survive
(`_dock_orient_loop`). Being saved needs *(every conformer OK)* **and** *(symmetry passes)*, and
a conjunction does not care about order: no saved pose, no score, and no tie resolution changes.
Checking it after the conformer statuses just keeps the N² scan off sets that could never be
saved anyway.

## Minimization

The symdock fork does **not** minimize the term: `minimizer.f:95` hard-sets it to zero, so a
minimized pose is refined against the protein grids alone and reports `l-l_vdW = 0.00` and a
Total without it. pyDOCK does the same by default, and `minimize_sym yes` instead recomputes the
term at every simplex evaluation and minimizes it along with the grid score.

It has to be recomputed every evaluation, and the reason is worth spelling out, because the
intuition that a rigid-body move cannot change a rigid dimer is wrong here. The operator is fixed
in the *receptor* frame — a fixed map of space, not a rigid link attached to the ligand. The mate
is rebuilt from wherever the molecule now is, so the two do not move together: a move `M` leaves
the interface alone only if it commutes with `S: x ↦ R·x + t`.

For a translation `d`, `S(x + d) - (S(x) + d) = (R - I)d`, which for a 2-fold operator is
`-2 d⊥`: translating the molecule 0.3 Å across the axis translates its mate 0.3 Å the *other*
way, and the two close by 0.6 Å. For a rotation `Q` about a line through `q`, the commutator is
`(R - I)(I - Q)(q - p)` for any point `p` on the symmetry axis — zero only when the rotation axis
*is* that line. So of the simplex's six degrees of freedom only two leave `l-l_vdW` fixed
(translation along the axis, rotation about the axis line); the other four move the monomers
against each other, and that is what `minimize_sym` optimizes. On the reference case the ligand
centroid sits ~2.6 Å off the axis, so its own rotations are firmly in the non-commuting four:

| perturbation of a docked pose | `l-l_vdW` |
| --- | ---: |
| none | −13.355 |
| translate 0.3 Å **along** the axis | −13.355 |
| rotate 5° about the **axis line** | −13.356 |
| rotate 5° about the axis **direction, through the centroid** | −16.232 |
| rotate 5° about a **perpendicular** direction | −13.562 |
| translate 0.3 Å **across** the axis | **+44.572** |

(The 0.001 on the third row is the operator not being a true isometry — `det R = 1.002` — which is
also why it must be applied raw.) In practice `minimize_sym` moves a pose 0.1-0.3 Å and rotates
it 4-7°, and `l-l_vdW` improves by 2-6 kcal/mol.

Recomputing costs roughly 6-7× per evaluation (an N² atom-pair loop against ~N grid lookups),
which is why it is opt-in.

Two consequences worth knowing. The clash filter becomes a hard wall in a gradient-free simplex —
the same `_BIG_ENERGY` wall bumps already use, and vertex 0 is always finite because the pose was
saved under the same filter, *provided `minimize` is given the same parameters the pose was
docked with*. And with `minimize_sym` off, a pose's pre- and post-minimization Totals are not
comparable, since only the former carries the term.

## Output

- **OUTDOCK** gains `l-l_vdW` in the column DOCK uses for `gist`, and one more space between
  `vdW` and `psol`, so everything from `psol` on sits one column later and the line is 192 wide
  (`symdock/src/search.f:113-116`). `outdock.read_outdock` recognizes it from the header;
  `format_line` writes it for any row carrying `lig_lig_vdw`. Verified byte-for-byte against a
  reference OUTDOCK.
- **mol2** gains a `Lig-Lig vdW` line between `Receptor Hydrophobic` and `Total Energy`. Unlike
  OUTDOCK this is a new line — `Gist` stays.
- **mol2, `sym_write_pair yes`** writes each entry as the **stacked pair** rather than the one
  molecule: one MOLECULE record of 2N atoms and 2M bonds, the docked copy as substructure
  1/`LIG1` and the mate the operator makes as 2/`LIG2`, the mate's bonds renumbered onto its own
  atoms. The interface is what SymDOCK scores, so this is usually what you want to look at; a
  viewer reads it as one object of two fragments. The `##########` header is untouched — the
  scores, `OXS` coordinates and per-atom breakdown all still describe the docked copy, and
  nothing about scoring, ranking or OUTDOCK changes. Off by default, since DOCK and the fork
  both write monomers. One caveat: a reader that takes an entry's atom count as the ligand's
  (`iter_poses` among them) will see twice as many.
- **scores.csv.gz** always has a `lig_lig_vdw` column, empty when there was no operator.

## Granular API

```python
from pydock.dock import (load_dockfiles, read_indock, read_db2, dock_ligand,
                         minimize, Symmetry, read_affine, symmetry_vdw_pose)

grids = load_dockfiles("dockfiles")          # picks up affine_transformation.txt
params = read_indock("dockfiles/INDOCK")

dock_ligand(lig, grids, params)                        # the operator in the dock files
dock_ligand(lig, grids, params, symmetry=my_operator)  # any operator, dock files untouched
dock_ligand(lig, grids, params, symmetry=Symmetry(rotation=R, translation=t))

minimize(pose, lig, grids, params)                     # grids only (the Fortran's default)
params.minimize_sym = True
minimize(pose, lig, grids, params)                     # grids + the lig-lig term

symmetry_vdw_pose(pose.xyz, lig, grids)                # the term alone, for one pose

from dataclasses import replace
dock_ligand(lig, replace(grids, symmetry=None), params)   # same dock files, no SymDOCK
```

`symmetry=None` means "whatever the dock files hold", so turning SymDOCK *off* for dock files
that have an operator means dropping it from them, as above. `scale_lig_lig_vdw = 0` is not the
same thing: it silences the term but leaves both rejection filters on.

`symmetry_vdw` / `symmetry_vdw_pose` in `scoring.py` are the readable vectorized twin of the
compiled kernel, in the same relationship as `score_pose` to `_dock_orient_loop`. Unlike the
kernel they evaluate every pair even for a rejected pose and return
`SymmetryTerm(energy, min_distance_sq, rejected)`, so you can tell which filter rejected it.
They are O(N²) in memory: one pose at a time, not screening.

## Parity

`tests/dock/test_symdock.py::test_reference_case`, skipped unless `PYDOCK_TEST_SYMDOCK` names a
directory with `dockfiles/`, `ligands/` and `OUTDOCK` from a symdock run (the lab's reference
case is not public). Against it, unminimized:

- **all 25 scored poses**: the same winning orientation and conformer set, and the same `matched`
  and `numscored` counters, exactly;
- every component, `l-l_vdW` included, within **0.008 kcal/mol** at OUTDOCK's two decimals;
- at the mol2's full precision, within **3.4e-3 kcal/mol** on Total and **5e-4** on `l-l_vdW`.

That residue is the expected f32/f64 gap: `check_set_sym.f` runs entirely in `real`, while pyDOCK
scores in double throughout.

The fork needed one fix first. Its `src/search.f` runs the seed loops to completion even after
`match_goal` is reached, so `match_method 2` returns far more orientations than asked for — 1260,
4300 and 5147 against a goal of 1000 — and a different pose wins. DOCK 3.8's own `search.f90`
leaves both loops as soon as the goal is met, and restoring those two checks in `search.f` is the
whole fix:

```fortran
                call fullmatch(..., hash, hashcount)

                if (match%nmatch .ge. options0%matchgoal) then   ! added
                  exit                                           ! added
                endif                                            ! added

              enddo
              if (match%nmatch .ge. options0%matchgoal) then     ! added
                exit                                             ! added
              endif                                              ! added
            enddo
```

The OUTDOCK compared against here is from a build carrying that. An *unpatched* rebuild of the
same source reproduces the lab's original run row for row (two components differ by 0.01, the
compiler's rounding), so those six lines are the only thing between the two runs.

## Cost

Over the reference case's 43 hierarchies (~46 atoms each, one core):

| | ms / hierarchy |
| --- | ---: |
| plain DOCK 3.8 (operator removed) | 23.2 |
| SymDOCK, `max_lig_lig_vdw 0` | 22.9 |
| SymDOCK, no energy ceiling | 22.9 |
| the patched symdock binary | 311 |

**Free, to within the noise** — not the paper's 2-3x over DOCK 3.8 — and ~13x faster than the
Fortran. Almost all of that 13x is the symmetry term alone: a gprof build of the fork spends
**81% of its run inside `set_fails_symmetry_op`**, and stock dock64 does the same 43 hierarchies,
with the same `matched` and `numscored`, in 2.1 s against symdock's 13.4 s. Strip the term out of
both and the Fortran is only ~2.6x slower than pyDOCK, which is this package's usual margin.

The term is cheap here because of **where the check sits**, not how fast the loop is.
`score_sets.f:296-313` runs it on every set of every match that is neither broken nor strained,
*before* any of that set's conformers are scored on the grids. pyDOCK runs it last, on the sets
whose conformers have all already passed the grid and bump gates — both are conjuncts of "this
set can be saved", so no pose, score or tie changes, but almost nothing reaches the N^2:

| per match | symmetry evaluations |
| --- | ---: |
| the fork (`set_fails_symmetry_op`) | 39.0 |
| pyDOCK (`_sym_vdw_set`) | **0.42** |

1,701,686 calls against 18,457, over the same 43,604 matches — **92x**. For most matches no set
qualifies at all, so pyDOCK never enters the loop.

What does run is also shorter than the full N^2. With ~46 atoms a set is 2,077 ordered pairs, and
the clash short-circuit ends the average call after 13 rows — 603 distance pairs, 29%. It is not
the first row: a real operator puts the mate close, so a clash is common but rarely immediate.
And what the term still costs it roughly wins back, since a set it rejects is a set whose
conformers nothing else has to score. A system whose poses rarely clash with their mate would pay
the other 71%.

## Deviations

1. **f32 → f64**, as above. Verdicts can flip for a sum within ~1e-4 of `max_lig_lig_vdw` (which
   is `0.0` in the reference INDOCK, so sums do land near it) or a distance within ~1 ulp of the
   threshold. The same class of difference pyDOCK already accepts on grid scores.
2. **Reduction order**, and one reciprocal where the Fortran writes two divides — `reassoc` is
   already in `_FM`. The per-row split into a distance pass and an energy pass is what lets the
   N² loop vectorize at all; a single fused loop carrying the clash `return` in its body does not.
3. **`symmetry_fail` over-reports.** pyDOCK labels a molecule that saved nothing and failed the
   symmetry gate anywhere. DOCK keeps one status per match, overwritten by each set-level
   rejection in set order, and reports the last match's — so with `max_lig_lig_vdw 0` it usually
   ends on a strained set and prints `No viable poses` where pyDOCK prints `symmetry_fail`. On
   the reference case that is 17 of 43 molecules, all of them molecules that produced no pose;
   every scored row agrees. Reproducing it needs DOCK's per-set status bookkeeping, which
   pyDOCK's set pre-filter erases — and pyDOCK cannot emit `No viable poses` at all, with or
   without symmetry, which is a pre-existing gap and not SymDOCK's.
4. Receptor preparation is **out of scope**: the paper also grows the fibril from 5 monomers to 15
   through the operator and its inverse before gridding, and pushes the low-dielectric boundary
   out for the electrostatic and desolvation grids (but not vdW). pyDOCK takes finished dock
   files. Deriving `R` and `t` from four point correspondences (Figure S1) is likewise a setup
   task.
5. The paper's **ANI-2x Monte-Carlo rescoring** is a separate offline tool, absent from the
   binary, the INDOCK and the outputs. Not implemented.
