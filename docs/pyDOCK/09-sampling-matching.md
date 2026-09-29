# 09 — Sampling: matching and the docking driver

This doc covers the **sampling** stage pyDOCK adds on top of the scoring POC:
turning a `db2` ligand plus a receptor sphere file into the same ranked, scored
pose set that DOCK 3.8's `dock64` binary produces. It is the counterpart to
`02`/`03` (which cover the scoring kernel that sampling reuses unchanged). Read
`01` first for where this fits, and `05` for the `db2` hierarchy this consumes.

The authoritative theory reference — traced line-by-line against `dock3/src/*.f`
during implementation — is
[`../../literature/DOCK3.8_ligand_matching_implementation.md`](../../literature/DOCK3.8_ligand_matching_implementation.md).
That file is the single best companion to this doc; here we summarize it and map
each piece to pyDOCK's `sampling/` code.

## What sampling does, in one paragraph

DOCK generates poses by **superimposing two labeled point sets by their internal
distances**. One set is the receptor's *matching spheres* (points in the pocket);
the other is the ligand's *rigid-fragment heavy atoms*. It finds groups of 4
sphere↔atom correspondences whose internal distances all agree (a "clique"),
computes the rigid rotation/translation that best superimposes them, and applies
that transform to every conformer of the ligand. Each transformed conformer is
scored with the existing grid kernel; the best-scoring poses per ligand are kept.
This is the Coleman et al. 2013 full distance-matrix matcher (which replaced the
DOCK 4 histogram-bin matcher of Ewing & Kuntz).

## The two point sets

| Set | Source | pyDOCK | count (B100 example) |
| --- | --- | --- | --- |
| Receptor matching spheres | `.sph` cluster file (`clread.f`) | `MatchingSpheres.xyz/color` | 19 |
| Ligand rigid heavy atoms | `db2` **R** records (`ligread2.f:421-459`) | `Ligand.match_xyz/match_color` | 11 |

The ligand is matched **only by its rigid fragment's heavy atoms** — not the
whole molecule, and *not* `db2lig%coords` (the full conformer pool). This is the
`jklyu 2019.04.01` fix at `search.f:336-338`; passing the wrong array is a classic
bug. The flexible remainder of the molecule rides along once the rigid fragment
is placed. See `pyDOCK/grids/spheres.py` (the `.sph` reader is a receptor
dockfile, bundled with the grids) and the `R`-record parsing in
`pyDOCK/ligand/db2.py`.

Colors are chemical-matching labels (donor/acceptor classes). They are **off by
default** (`chemical_matching no`) and are 0/unused in the test set; the code
supports them (`_color_ok`) but the default path ignores them.

## Matching in internal-distance space

Everything is done on pairwise-distance matrices, which are rotation/translation
invariant (`intdis.f` → `internal_distances`). Two matrices are built once per
ligand: `disr` (receptor, R×R) and `disl` (ligand, L×L). **Naming trap from the
Fortran:** both live in the `spheres0` struct but `disl` is the *ligand* matrix
and `disr` the *receptor* matrix.

The matcher (`fullmatch.f` → `sphsfromdists.f` → `combinematches.f`), reimplemented
in `pyDOCK/sampling/match.py`:

1. **Seed pair.** Every ordered pair `(centrl, centrr)` of one ligand sphere and
   one receptor sphere is tried as a clique anchor (the outer double loop in
   `run_matching`).
2. **`_sphs_from_dists`** (adjacency list): collect every other pair `(lp, rp)`
   whose distance *to the seed* agrees: `|disr[centrr,rp] − disl[centrl,lp]| ≤
   tol`. The seed is always row 0. This is the Ewing/Kuntz distance-compatibility
   construction with **no histogram binning** — raw distances, direct comparison.
3. **`_combine_matches`** (clique enumeration): walk increasing combinations of
   the adjacency rows (seed always included) to form node sets of size
   `minnodes..maxnodes` (= 4 in practice; 3 non-collinear points define a rigid
   transform, 4 for robustness in 3D). The *order* of enumeration matters (see
   "match goal" below), so whatever the walk does, it must emit cliques in
   `places[]` lexicographic order.
4. **`_other_dist_check`**: `_sphs_from_dists` only guaranteed seed→node
   consistency (pairs 1-2, 1-3, 1-4). This checks the *remaining* pairs
   (2-3, 2-4, 3-4). Passing makes the node set a full clique — all internal
   distances match, i.e. a geometrically valid rigid superposition. Skipping this
   yields garbage fits.

> **Implementation note.** The description above is the *semantics*, and they are
> exact. The shipped kernel no longer walks 3 and 4 that way: `_combine_matches`
> is a **depth-first walk with incremental distance pruning**, and
> `_other_dist_check` is gone — folded into it. Same accept set, same
> first-encounter order, 4.0× faster; the argument and its property test are in
> [`15-kernel-deviations.md`](15-kernel-deviations.md) #1.
5. **`_degeneracy_check`**: order-independent dedup. Each node hashes to
   `lig + rec·MAXPTS`; a set already seen (in any order) is skipped. This makes
   the pose set deterministic and non-redundant across seeds and tolerance steps,
   and is why raising the match goal only *adds* poses.
6. **`orient` + `_set_rotation`**: fit and store the transform (next section).

## `orient`: Hermans–Ferro, not Kabsch

`orient` (`orient.f`) computes the least-squares rotation superimposing the ligand
clique atoms onto the receptor clique spheres via an **iterative Jacobi-style
plane-rotation** scheme (Hermans & Ferro), `tol = 0.001`, ≤ 100 iterations. It is
*not* SVD/Kabsch.

This distinction is load-bearing for faithful reproduction. For a **loose** clique
(the accepted distance mismatch can be up to `dismax`, e.g. 0.24 Å in B100's
rank-1), Hermans–Ferro converges to a *different, slightly higher-RMS* rotation
than Kabsch. DOCK uses Hermans–Ferro, so pyDOCK must too — a Kabsch port would
diverge from DOCK's actual coordinates by fractions of an Ångström (amplified by
the lever arm on atoms far from the clique centroid). pyDOCK's `orient` reproduces
DOCK's rotation closely enough that final pose coordinates match to ~1e-4 Å. Do
not "fix" `orient` to use SVD.

**This was since tested, and the warning holds.** A Kabsch solve is available
behind `DockParams.orient_kabsch` / INDOCK `orient_kabsch yes` (closed-form 3×3
SVD via Cardano, `_kernels._orient_kabsch`), and it is off by default because:

- Kabsch is indeed the better fit — lower residual on **2192/2192** real cliques,
  never worse, confirming the "slightly higher-RMS" claim above (mean residual
  0.328532 vs 0.327359).
- And it diverges from dock64 exactly as predicted: `nscored` agreement over 702
  ligands drops **0.937 → 0.125**; on B100, `nscored` 7268 → 7240 and `saved`
  73 → 88.
- The better fit does **not** dock better — across 108 ligands the best-pose Total
  is a coin flip (better 46.2%, worse 53.8%, median +0.026 kcal/mol). Fitting the
  matching-sphere clique more tightly is not the docking objective.
- And there is nothing to buy: `orient` is <0.2% of end-to-end runtime, so being
  2.33× faster per call is worth 0.7% overall — inside the noise.

Full data in [`15-kernel-deviations.md`](15-kernel-deviations.md) #15.

Given a clique, `orient(xor, xos)` returns `(rotation, cgr, cgl)`: the receptor and
ligand clique **centroids** and a proper 3×3 rotation with `rotation @ (xos − cgl) ≈
(xor − cgr)`. `_set_rotation` stores `lig_center = cgl`, `rec_center = cgr`, `rotation` per
orientation. (Fortran's intermediate variable names `ligsphcoords`/`recsphcoords`
in `fullmatch`/`combinematches` are swapped relative to their contents; the data
flow — `spcorr`=receptor, `tcorr`=ligand — is what's correct. See the theory doc
§4's "critical naming caveat.")

## The transform

Applying an orientation to a conformer (`transfm_conf.f` → `transform_conf`), per
atom:

```
p = rec_center + rotation @ (coord − lig_center)
```

Translate the ligand so its clique centroid is at the origin, rotate, then
translate onto the receptor clique centroid. Vectorized as
`(coords − lig_center) @ rotation.T + rec_center`.

## Match goal and adaptive tolerance

The tolerance `curdislim` starts at `dislim` (0.05 Å) and, under `match_method 2`,
**grows by `disstep` until enough orientations are found** (`search.f:326-389` →
`run_matching`):

- Sweep all seeds; break the moment `nmatch ≥ matchgoal` (this is why the final
  count lands slightly over the goal — B100 stops at 1010, not exactly 1000).
- After a full sweep, stop if `nmatch ≥ matchgoal`, or `curdislim > dismax`, or
  (online) wall-time exceeds `timeout`; otherwise grow the tolerance and re-sweep.
- The dedup hash **persists across sweeps**, so growing the tolerance only adds
  new poses; nothing is re-emitted.

`match_method 1` is a single fixed-tolerance sweep; `3` is adaptive driven purely
by `dismax`/`timeout`. Defaults in `setdef.f` are `match_method 1`,
`minnodes=maxnodes=3`; **pyDOCK's `DockParams` field defaults instead mirror a
typical production INDOCK** (`match_method 2`, 4 nodes). Either way,
`read_indock` populates every field from the actual INDOCK, which is the source of
truth — the dataclass defaults only matter if you construct `DockParams()` by hand.

`DockParams` is a plain **mutable** dataclass: `read_indock(path)` fills it from a
file, a bare `DockParams()` gives the defaults above with no file, and any field
can be tweaked in place (`params.number_save = 100`) before docking. Every
construction echoes the resolved parameter block to stdout via `__post_init__`
(so both a hand-built `DockParams()` and `read_indock` announce themselves); pass
`verbose=False` to silence it, or `print(params)` to dump the block on demand. The
`verbose` flag is excluded from `repr`/`eq`, so two param sets compare equal
regardless of how they were logged.

> **Offline caveat.** pyDOCK ignores `timeout` (there is no wall clock to race).
> For runs that reach `matchgoal` before `dismax` (the common case), this changes
> nothing. A ligand that would have *timed out* mid-sweep in DOCK will instead run
> to `dismax` in pyDOCK, potentially generating a few extra high-energy poses.

## The driver: scoring, gating, saving

`dock_ligand` (`pyDOCK/sampling/dock.py`) ports `search.f` +
`score_mol.f`/`score_sets.f`/`doall_conf.f` + `ligscoretype.f`:

1. Size filter on heavy-atom count (`natmin..natmax`).
2. Build `disl`/`disr`, run `run_matching` → `nmatch` transforms (`matched`).
3. For each orientation:
   - **Score the rigid conf (conf 0) first.** Transform it; if any atom is outside
     the scoring box → `OUTSIDEGRIDS`; else if its vdW > `bmpvdwrigid` → `BUMPED`.
     Either kills the whole orientation (a clashing/out-of-box rigid fragment can't
     yield a valid pose).
   - Otherwise score every other conf once (the "not doing clouds" branch scores
     all confs up front; sets then sum member-conf scores).
   - For each **set** (a complete conformation = a list of confs), if all its confs
     are `ALLOKAY`, sum their component scores (scaled; all scales are 1.0 here) to
     a `Total = elect + vdW + psol + asol`. **Strain is excluded** because
     `internal_scale = 0` — the reported `tStrain`/`mStrain` come straight from the
     `db2` set records and never enter `Total` or the ranking.
   - `_save_set_score` inserts each good `(match, set)` into a top-`nsav` list.
4. Rank the survivors and rebuild each kept pose's full-molecule coordinates.

### The scoring box (outside-grid gate)

`grid_limits(dockfiles)` reproduces `og_precomputelimits` (`grid_reader.f`): the
intersection of the vdw, solvation, and phi grid boxes. An atom outside
`[allmin, allmax]` in any axis rejects its whole conf. The formulas are:
vdw `[offset, offset + grdpts·grddiv]`; solv `[(smax−scadif)/sperang,
smax/sperang]`; phi `[(1−goff)/phiscale + oldmid, (nsize−1−goff)/phiscale +
oldmid]` with `goff = (nsize+1)/2`; then elementwise `max` of mins and `min` of
maxes.

### `save_set_score`: the top-N insertion and its tie rule

`_save_set_score` keeps `saved` sorted ascending by `Total` (best first), length
≤ `nsav`, and reproduces DOCK's **strict-inequality tie rule** exactly
(`ligscoretype.f:207-330`):

- a candidate **equal** to the current worst saved score is **dropped**;
- **better** than the worst is inserted (dropping the worst when the list is full);
- **worse** than the worst is appended only while the list isn't full.

This tie rule is why B100 keeps **73** poses, not 100: as the list fills, many
degenerate orientations produce Totals equal to the current boundary and get
dropped. Get this rule subtly wrong and the saved count (and which poses survive
near the boundary) drifts.

### `matched` and `nscored`

- `matched` = number of stored orientations (= `nmatch`).
- `nscored` = number of **conformers scored**, *not atoms*: `chemscore.f:164`
  increments the counter once per conf that passes the outside-grid gate. pyDOCK
  returns `1` per scored conf accordingly. Confs rejected by the box aren't
  counted; a match whose rigid conf is out of the box contributes 0. This makes
  `nscored` an emergent geometric check — B100 reproduces `7268` exactly.

## Module map

```
pyDOCK/sampling/
├── params.py     DockParams + read_indock       (dokw.f, setdef.f, ckparm.f)
├── match.py      internal_distances, orient,     (intdis.f, orient.f,
│                 run_matching + clique helpers     sphsfromdists.f,
│                                                    combinematches.f,
│                                                    otherdistcheck.f,
│                                                    degeneracycheck.f,
│                                                    fixpts.f, set_rotation.f,
│                                                    search.f:326-389)
└── dock.py       dock_ligand + DockedPose        (search.f, score_mol.f,
                  + grid_limits + transform_conf   score_sets.f, doall_conf.f,
                  + save                           ligscoretype.f, transfm_conf.f)
```

The receptor **matching-sphere reader** lives one level up in
`grids/spheres.py` (`MatchingSpheres` + `read_matching_spheres`, porting
`clread.f`): a `.sph` cluster is a receptor dockfile, so its reader sits with the
grid readers and `load_dockfiles` bundles it into `Dockfiles.matching_spheres`.

Plus: `ligand/db2.py` extended to parse the `R/X/C/S` hierarchy into `Ligand`
(previously M+A only); and `scoring.py` grew `score_atoms`, factored out of
`score_pose` so the per-conformer path reuses the identical, verified kernel.

### Numba-readiness

The hot loops (`internal_distances`, the clique helpers, `orient`, `run_matching`,
`transform_conf`) were written as **typed, preallocated, scalar-loop functions with
no Python objects in the inner path** — the same staging that let `scoring.py` be
JIT-ready. That staging paid off: `@njit` **is now applied** — the clique helpers,
the fused per-conformer scorer, and the whole orientation loop are compiled in
`pyDOCK/sampling/_kernels.py`, and `run_matching`/`dock_ligand` are thin wrappers
around them. This dropped the pure-Python matcher from ~10 s/ligand to ~28 ms (full
dock ~38 ms). See [`11-numba-acceleration.md`](11-numba-acceleration.md) for the
build, the fidelity constraints it preserves, and how it was profiled. Internal
indexing in `match.py`/`_kernels.py` is deliberately **1-based** (arrays sized
`n+1`, index 0 unused) to mirror the Fortran statement-for-statement.

## Fidelity notes (reproduce, don't paper over)

- **Distance math is float32.** `internal_distances` returns float32 and the
  tolerance test runs in float32, matching DOCK's `real` arithmetic at the
  `|Δdist| ≤ tol` boundary. This is what makes the *exact* orientation count
  (1010) reproducible — a float64 comparison flips a handful of borderline pairs
  and the count drifts. Scoring stays float64 (already validated); the rotation
  is float64 (sub-1e-4 Å effect).
- **Enumeration order + hash dedup** must be exact to reproduce the exact pose
  *set* and the match-goal cutoff. Both are ported directly.
- If `matched`/pose-count/`nscored` ever drift on a new case, suspect (1) float32
  vs float64 in the distance comparison, (2) the strict-inequality tie rule, or
  (3) the outside-grid box.

## Sampling gotchas

- **`db2` X record is `coordnum atomnum confnum x y z` (6 fields).** Reading xyz
  from the wrong offset (e.g. `confnum x y`) scrambles every conformer while
  leaving the `R`-record match spheres correct — so matching still hits the right
  count but every score is wrong. (`db2formats.f` `DB2COORD`;
  `pyDOCK/ligand/db2.py`.)
- **`db2` S records: a set can span multiple member lines.** The header gives the
  member-line count; that many following lines' conf ids concatenate into one set.
  Don't assume strict header/member alternation — it breaks on multi-conf sets.
  (`db2formats.f` `DB2SET1`/`DB2SET2`.)
- **`nscored` counts confs, not atoms** (`chemscore.f:164`, above).
- **`orient` is Hermans–Ferro, not Kabsch** (above; now measured — a Kabsch
  build drops `nscored` agreement to 0.125). Verifying it against a Kabsch
  reference will show a *deliberate* discrepancy on loose cliques.
- **`matchnum` numbering matches DOCK's** because the seed loop, tolerance growth,
  and dedup order are reproduced — a useful cross-check, but it only holds if all
  three are faithful.
- **`mol2_score_maximum` (`bmptotal`) gates the mol2 file, not the saved list.**
  All `nsav` survivors appear in OUTDOCK; only those with `Total < bmptotal` are
  written to `poses.mol2` (B100: 73 saved, 44 written).

## Pointers

- Theory: `../../literature/DOCK3.8_ligand_matching_implementation.md`
  (Coleman 2013; Ewing & Kuntz; Kuntz 1982). DISI:
  `disi_pages/Sphere Matching.txt`, `disi_pages/SPHGEN.txt`,
  `disi_pages/Generating the Matching Spheres file.txt`.
- Code: everything under `pyDOCK/sampling/`, plus `pyDOCK/ligand/db2.py` and
  `pyDOCK/scoring.py:score_atoms`.
- Verification: `10-sampling-verification.md`.
