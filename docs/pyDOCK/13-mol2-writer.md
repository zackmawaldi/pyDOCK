# 13 — The mol2 writer (saving dock results)

`09`–`10` end with a `DockResult` in memory. This doc covers the last mile:
turning that result into the `poses.mol2` file DOCK 3.8 writes, reproducing
`dock3/src/mol2write.f` **byte-for-byte**. It is the inverse of the reader in
`05` (`pyDOCK/ligand/mol2.py:iter_poses`), and lives in the same module
(`write_poses_mol2`). Read `05`'s "`poses.mol2`" section first for the file's
shape; this doc is about producing it exactly.

## Why byte-exact, and why it's the hard part

Nothing about *saving* a pose is numerically hard — the scores and coordinates
are already computed. The difficulty is entirely in **matching DOCK's fixed-format
Fortran output character-for-character**, because the reference files
(`test_cases/docked/bbs/*_poses.mol2`) were written by the `dock64` binary and are
the ground truth pyDOCK is checked against. Getting a column wrong, or a trailing
space, means the writer "works" but no longer round-trips. So the writer is a
faithful port of two things:

- **`mol2write.f`** — the field *order* and *content* (which score goes on which
  line, in what sequence).
- **`mol2sav.f:14-52`** — the Fortran `FORMAT` strings that control *spacing*.

## API

```python
result = dock_ligand(lig, dockfiles, params)

result.write_mol2("poses.mol2", lig)                     # method (ergonomic)
write_poses_mol2("poses.mol2", result, lig)              # function (same thing)
```

`lig` (the `Ligand` the result was docked from) is required: the pose only
carries per-orientation data (scores, xyz, the matched clique), while atom
names/types/charges, bonds, and the molecule metadata (SMILES, protonation,
…) all come from the `db2`. Keyword options:

| keyword | default | meaning |
| ------- | ------- | ------- |
| `number` | `1` | this ligand's index in a batch run (`lignumber`; OUTDOCK `Number`) |
| `ligand_source_file` | `""` | the input `db2` path DOCK records verbatim (`options0%ligfil`) |
| `cloud` | `1` | cloud number (`cloudnum`; 1 when clouds are off) |
| `flexreccode` | `"1"` | flexible-receptor combination code (`pose_reccode`; `"1"` for a single rigid receptor) |
| `score_max` | `None` | if set, write only poses with `Total < score_max` — see [the cutoff](#the-mol2_score_maximum-cutoff) |

`number`, `ligand_source_file`, `cloud`, and `flexreccode` are **run context**
that a `DockResult` cannot know on its own; they default to the single-ligand,
single-receptor case. A `.gz` path is gzip-compressed, as DOCK writes it.

To include a per-atom score breakdown in the output, set `per_atom_scores` in
INDOCK (or `params.per_atom_scores = True`) before docking — see
[Per-atom scores](#per-atom-scores-per_atom_scores).

## The header field order

`write_poses_mol2` emits, per pose, the non-minimizer branch of
`mol2write.f:120-250` verbatim:

```
Name Protonation SMILES "Long Name" FlexRecCode Number "Ligand Source File"
Rank Setnum Matchnum  OXR×4 OXS×4  Cloud
Electrostatic Gist "Van der Waals" "Ligand Polar Desolv" "Ligand Apolar Desolv"
"Total Strain" "Max Strain" "Receptor Desolvation" "Receptor Hydrophobic"
"Total Energy" "Ligand Charge"  Arbitrary×(mlines-4)  "Ligand Energy"
```

then a blank line, the `@<TRIPOS>MOLECULE`/atom-count block, three blank lines,
`@<TRIPOS>ATOM`, and `@<TRIPOS>BOND`. Poses concatenate with **no** separator —
the last bond line is immediately followed by the next pose's `Name` line.

**In-scope zeros.** `Gist`, `Receptor Desolvation`, `Receptor Hydrophobic`, and
`Ligand Energy` are written as `0.000000`. These are the score terms the current
pyDOCK scope doesn't implement (see the README roadmap); DOCK's test INDOCK also
leaves them zero, so the output matches. `Total Strain`/`Max Strain` are the
per-set `tStrain`/`mStrain` carried on the pose — reported but **not** in `Total`
(`internal_scale = 0`; see `09`).

## The two Fortran formatting quirks

Everything about the spacing reduces to emulating two behaviors. Both are in
`pyDOCK/ligand/mol2.py` (`_right_justify`, `_char_field`, `_comment`).

### 1. `Aw` on a `CHARACTER(len=L)` variable

Fortran's `Aw` edit descriptor, applied to a character *variable* of declared
length `L`:

- if `w > L`: right-justify — emit `w - L` leading blanks, then the `L`
  characters;
- if `w ≤ L`: emit the leftmost `w` characters.

The value is padded/truncated to `L` **on assignment**, *before* the descriptor
runs. This is why the declared length matters, not the trimmed string length.

**Worked example — the SMILES 3-space gap.** `mol2sav.f`'s `MOL2A` writes the
value with `a80`. `smiles` is declared `character(len=78)` (`db2type.f:25`). So
`a80` of a len-78 variable emits `80 - 78 = 2` leading blanks, and the `1x`
before it adds one more → the value starts **3** spaces after the colon:

```
##########               SMILES:   Cc1c(C(=O)N(C)C)sc2c(Br)csc12
                                ^^^ 1x + 2 (a80-over-len78)
```

Contrast `Ligand Source File`: `options0%ligfil` is `character(len=255)`, so
`a80` takes the *leftmost 80* (no leading blanks) and the path starts just **1**
space after the colon. Same format string, different declared length, different
output. The writer stores each field at its declared length and applies `_right_justify`;
the lengths (from `db2type.f`) are:

| field | var | declared len | a80 leading blanks |
| ----- | --- | ------------ | ------------------ |
| Name / MOLECULE code | `refcod` | 16 | — (a20/a17) |
| Protonation | `protcod` | 9 | — (a20) |
| SMILES / Long Name / Arbitrary | `smiles`/`molname`/`arbitrary` | 78 | 2 |
| Ligand Source File | `ligfil` | 255 | 0 (leftmost 80) |
| FlexRecCode | `pose_reccode` | ≥80 | 0 (leftmost 80) |
| atom name | `atom_name` | 4 | — (a4) |
| atom type | `atom_type` | 5 | — (a5) |
| bond type | `bond_type` | 2 | — (a2) |

Because `refcod`/`protcod` are *short* (< 20), their `a20` writes are
right-justified — e.g. `Name:     B64` is `1x` + `a20("B64"+13 blanks)` trimmed.

### 2. `gzwrite` trims trailing blanks

DOCK writes each line as `TRIM(molbuf)` — trailing blanks are stripped. So
`FlexRecCode: 1` (an `a80` field holding `"1"` + 79 blanks) ends right after the
`1`, and a bond line's `a2` type `"1 "` prints as `1`. The writer applies a
`.rstrip(" ")` to every assembled line to match.

## Atom and bond lines

```
MOL2ATOM = (1x,i6,1x,a4,4x, f10.4,1x,f10.4,1x,f10.4, 1x,a5,1x,i6,2x,a4,2x,f7.4)
MOL2BOND = (i6,i5,i5,1x,a2)
```

The residue column is a constant `1  LIG1` (`mol2write.f:239`). The atom charge
is the `db2` A-record charge (`f7.4`); the MOLECULE count line writes
`total_atoms total_bonds INT(total_charge) 0 0` as five `i5`. The three blank
lines between the count line and `@<TRIPOS>ATOM` are one buffer written thrice
(`mol2write.f:226-229`) — reproduced literally.

## Edge cases

### The `f11.3` strain truncation

The subtle one. The `db2` S-record header carries `tStrain` and `mStrain`, and
DOCK reads them with **fixed-width** `f11.3` fields (`DB2SET1_S`;
`ligread2.f:512`), not whitespace tokens. The `db2` writer emits the strain
columns *too wide*, so `mStrain`'s leading spaces overflow the 11-char field and
its **last digit is dropped**:

```
S      4      1   6 0 0      +2.928      +2.739
                   tStrain └cols 25-35┘ └cols 36-46┘ = "      +2.73"  → 2.73, not 2.739
```

DOCK therefore *reports* `Max Strain: 2.730000`, and the OUTDOCK `mStrain` column
agrees (`2.73`). pyDOCK's `db2` reader (`pyDOCK/ligand/db2.py`, the `S` branch)
reads both strains by column (`raw[24:35]`, `raw[35:46]`) precisely to reproduce
this. A naive `line.split()` would give `2.739` and the `Max Strain` line would
never match. This is the only place the mol2 output depends on a `db2`-reading
quirk rather than on the format strings.

### The `mol2_score_maximum` cutoff

DOCK writes only the poses with `Total < mol2_score_maximum` (INDOCK;
`DockParams.mol2_score_max`, `100` in the test set) — for B100 that's 44 of the 73
saved poses. Pass `score_max=params.mol2_score_max` to reproduce that subset. Because
`result.poses` is ranked by `Total`, the kept poses are always the top-`k`
*prefix*, so their `Rank` fields stay consecutive from 1 — no renumbering needed.
Left `None`, every saved pose is written.

### `OXR`/`OXS` are always four rows

`mol2write.f:144-155` hardcodes `do i = 1,4`, writing four receptor (`OXR`) and
four ligand (`OXS`) clique-sphere coordinates regardless of `nodes_maximum`. The
test INDOCKs use `nodes_maximum 4`, so the matched clique has exactly four nodes
and the pose's `matched_rec_spheres`/`matched_lig_spheres` arrays carry four rows. These are the *exact clique*
DOCK matched — see `10` for how they double as a transform-debugging oracle.

### Run-context and multi-entry files

`Number` is the ligand's index across the *whole run*, and a single `db2` file
can hold several stacked entries (same `refcod`, different protomer/conformer
expansion) that DOCK docks as separate ligands with incrementing `Number`. The
writer can't infer these; pass `number=` when reproducing a batch. (`read_db2(…)`
returns every stacked entry as a `list[Ligand]` — see `05`.)

## Per-atom scores (`per_atom_scores`)

With `per_atom_scores yes` in INDOCK (or `params.per_atom_scores = True`), DOCK
writes a per-atom score breakdown into each pose — one header comment plus one
line per atom, inserted right after `Ligand Energy` and before
`@<TRIPOS>MOLECULE` (`mol2write.f:196-214`):

```
# num electro vdwattr vdwrepu polsolv apolsol rdesolv rhydroe totalscore fullpol fullapo
#   1    0.38   -0.78    0.18    0.20   -0.09    0.00    0.00      -0.12    0.43   -0.20
...
```

The line format is `mol2sav.f`'s `MOL2ASD` =
`('#',1x,i3,1x,7(f7.2,1x),f10.2,1x,2(f7.2,1x))`: the atom number, seven `f7.2`
columns, one `f10.2` total, then two trailing `f7.2`. Columns
(`rescore_byatom.f:168-182`):

| column | source | notes |
| ------ | ------ | ----- |
| `electro` | `atom_es` | electrostatic |
| `vdwattr` | `atom_vas` | vdW **attractive** = `-√B·b_term` |
| `vdwrepu` | `atom_vrs` | vdW **repulsive** = `√A·a_term` |
| `polsolv` | `atom_ps` | ligand polar desolvation |
| `apolsol` | `atom_as` | ligand apolar desolvation |
| `rdesolv` | `atom_rd` | receptor desolvation — **0.00** (out of scope) |
| `rhydroe` | `atom_hs` | receptor hydrophobic — **0.00** (out of scope) |
| `totalscore` | `atom_score` | sum of the seven columns above |
| `fullpol` | `-atom_polsolv` | full (unoccluded) polar desolv cost, from the `db2` |
| `fullapo` | `-atom_apolsolv` | full apolar desolv cost, from the `db2` |

### Where the cost goes — the clean part

DOCK does **not** carry per-atom scores through the search; the hot loop keeps
only the four summed components. When it writes a saved pose with the flag on it
*re-scores that pose's atoms* (`mol2write.f:106` "have to score each atom"; each
`*_search.f` keeps a separate `atomscore !recalculate per atom scores`). pyDOCK
mirrors this, but at the layer that respects its module boundaries:

- `dock_ligand`, **only** when `params.per_atom_scores`, calls the verified
  `score_pose_by_atom` on each survivor's *final* (post-minimize) coordinates and
  attaches the result to `DockedPose.atom_scores` (`None` otherwise). The cost is
  the `≤ number_save` kept poses, never the thousands of scored orientations — the
  njit kernel is untouched.
- The writer stays a pure serializer: it reads the arrays off `pose.atom_scores`
  and `-lig.polsolv`/`-lig.apolsolv`, needing no grids and no scoring import — so
  `ligand/mol2.py` keeps its independence from `sampling`/`scoring` (see `06` and
  the `TYPE_CHECKING` guard).

`score_pose_by_atom` splits vdW into its attractive/repulsive halves
(`AtomScoreComponents.van_der_waals_attractive`/`_repulsive`) to feed
`vdwattr`/`vdwrepu`; summing any per-atom column reproduces the pose's
corresponding summed component exactly (all INDOCK scales are 1.0 in scope, so the
block is unscaled like `score_pose`).

### Verification — `per_atom_scores_test.py`

`dock64` was run with `per_atom_scores yes` on four building blocks (references +
the `INDOCK.per_atom` used live in `test_cases/docked/bbs/per_atom/`). The test
docks each in pyDOCK with the flag on and compares every per-atom column against
dock64, aligned by `(setnum, matchnum)`, at the `f7.2` print precision:

- **8,827 / 8,900 per-atom lines (99.2 %) are byte-identical** across 344 poses.
- The rest differ by exactly one last-place unit (`0.01`) — the same ~1e-3
  float32 grid-precompute drift documented in `08`/`15`, occasionally tipping a
  value across the rounding boundary. `rdesolv`/`rhydroe` are `0.00` on both sides
  (zero in these cases); a receptor where they're nonzero would diverge.

## Verification — `mol2_write_test.py`

Two independent checks against `xreal_0_BBs_poses.mol2`:

1. **Formatter round-trip (byte-exact).** Parse the reference pose blocks back
   out — every header field, `OXR`/`OXS`, and the atom coordinates — feed those
   exact numbers through `write_poses_mol2`, and require the output to equal the
   reference *byte-for-byte*. Run over every **single-entry** building block in
   the file: **223 ligands / 20,324 pose blocks** pass, exercising varied atom
   counts, charges, bond types, SMILES lengths, and arbitrary lines. This
   isolates the column layout from pyDOCK's own compute.
2. **End-to-end.** Dock B100 from scratch and write it with
   `score_max=params.mol2_score_max`. **Zero** format differences vs the reference; the
   only differing lines are numeric (score/coordinate columns), and only within
   the documented float32 drift (worst `0.0049` < `0.05`). See `08`/`10` for why
   that residual exists.

The round-trip is the strong claim: given identical numbers in, the bytes out are
identical, so the writer reproduces `mol2write.f` exactly. The multi-entry
building blocks (57 of 280 names) are skipped only because the *test harness*
can't align a stacked `db2`'s entries to reference blocks — not a writer
limitation.

## Pointers

- pyDOCK: `pyDOCK/ligand/mol2.py` (`write_poses_mol2`, `_right_justify`, `_char_field`,
  `_comment`, `_atom_score_lines`, the line builders); `pyDOCK/ligand/db2.py`
  (M2–M5 metadata + B records + the fixed-column strain read); `pyDOCK/sampling/dock.py`
  (`DockedPose.matched_rec_spheres`/`matched_lig_spheres`, `.atom_scores`,
  `DockResult.write_mol2`); `pyDOCK/scoring.py` (`score_pose_by_atom`);
  `mol2_write_test.py`, `per_atom_scores_test.py`.
- DOCK 3.8: `dock3/src/mol2write.f` (field order + per-atom block),
  `dock3/src/mol2sav.f:14-52` (format strings incl. `MOL2ASD`),
  `dock3/src/rescore_byatom.f` (per-atom score recompute), `dock3/src/db2type.f`
  (declared lengths), `dock3/src/ligread2.f:512` and `dock3/src/db2formats.f`
  (`DB2SET1_S` strain read).
- Related docs: `05` (the `poses.mol2` reader + `db2` records), `09`/`10` (what
  produces the `DockResult` being written), `07` (scoring gotchas).
