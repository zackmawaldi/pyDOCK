# 05 — Ligand file formats

This doc describes the two ligand-side file formats pyDOCK reads: `db2`
(atom properties + conformer hierarchy) and `poses.mol2` (DOCK's pose
output). After reading you should be able to parse either by hand and
know exactly which fields pyDOCK consumes vs. skips.

## `db2` — DOCK's ligand database format

A `.db2` file describes one molecule (or, as we'll see, several stacked
copies of one molecule's protonation states) as a *pool of atoms* plus a
hierarchy of conformations built from that pool. Each line begins with a
single-letter record-type tag:

| Tag | Purpose                            | pyDOCK reads? |
| --- | ---------------------------------- | ------------- |
| `M` | Molecule header (5 lines per entry) | yes (first M1 only) |
| `A` | Atom properties                    | yes           |
| `B` | Bond                               | no            |
| `X` | Coordinate (atom·conf pose)        | no (POC)      |
| `R` | Rigid fragment                     | no (POC)      |
| `C` | Conformer index                    | no (POC)      |
| `S` | Set                                | no (POC)      |
| `D` | Set conformer member               | no (POC)      |
| `E` | End marker                         | no            |

The conformer hierarchy (`X/R/C/S/D`) is what DOCK's sampler uses to
enumerate flexible-ligand poses. The pyDOCK POC scores a single pose
whose xyz comes from `poses.mol2`, so it ignores the hierarchy and reads
only the per-atom properties.

Reference: `dock3/src/db2formats.f` (Fortran format strings),
`disi_pages/All About DB2 Files.txt`, `disi_pages/DB2 File Format.txt`.

### M records

There are 5 M lines per entry (M1..M5):

- **M1** (`dock3/src/db2formats.f:15-17`):
  ```
  (2x, a16, 1x, a9, 1x, i3, 1x, i3, 1x, i6, 1x, i6, 1x, i6, 1x, i6, 1x, i6, 1x, i6)
  ```
  Fields: zincname (16 chars), protname (9 chars), #atoms, #bonds, #xyz,
  #confs, #sets, #rigid, #maxmlines, #clusters. Sample:
  ```
  M L93054                fake  49  52   2311    470    600      8      5      0
  ```
  So 49 atoms, 52 bonds, 2311 coordinate entries, 470 confs, 600 sets.
- **M2** (`db2formats.f:19-20`, `(2x, f9.4, 1x, f10.3, 1x, f10.3, 1x, f10.3, 1x, f9.3)`):
  total charge, total polar solv, total apolar solv, total solv, surface
  area. Used as a header-level sanity check; pyDOCK does not consume.
- **M3, M4, M5** (`db2formats.f:22`): SMILES, long name, arbitrary. Skipped.

### A records

Per-atom (`dock3/src/db2formats.f:24-26`):
```
(2x, i3, 1x, a4, 1x, a5, 1x, i2, 1x, i2, 1x, f9.4, 1x, f10.3, 1x, f10.3, 1x, f10.3, 1x, f9.3)
```

Fields, in order:

| Col | Field        | pyDOCK uses? | Meaning |
| --- | ------------ | ------------ | ------- |
| 1   | atom index   | no  | 1-based atom number in the molecule's atom list |
| 2   | atom name    | yes | string like `C1`, `N4`, `F1`; used to assert ordering against mol2 |
| 3   | sybyl type   | yes (stored) | Tripos SYBYL atom type (e.g. `C.3`, `N.am`); not used in scoring |
| 4   | vdwtype      | **yes** | AMBER vdw type index (1-26), 1-based. Used as `vdwtype - 1` to look up `√A`, `√B` |
| 5   | color        | no  | Matching-sphere chemistry class; only used during sphere-matching |
| 6   | charge       | **yes** | Partial charge, in `e` |
| 7   | polsolv      | **yes** | Per-atom polar solvation energy (typically ≤ 0) |
| 8   | apolsolv     | **yes** | Per-atom apolar solvation energy |
| 9   | totalsolv    | no  | Sum of polsolv + apolsolv, redundant |
| 10  | surfarea     | no  | Per-atom solvent-accessible surface area |

Sample (from L93054):
```
A   1 C1   C.3    5  7   -0.1100     +0.390     +0.170     +0.560     8.320
```

So atom C1 has vdwtype 5 (sp3 C), color 7, charge −0.11, polsolv +0.39,
apolsolv +0.17. (Polsolv and apolsolv here are positive because the atom
is hydrophobic; for a polar oxygen like O1 they're sharply negative.)

pyDOCK uses whitespace tokenization on A lines (not column slicing)
because the numeric fields are space-padded and the only string fields
are at known token positions. See `pyDOCK/ligand/db2.py:read_db2`.

### Multi-entry stacking — the surprise

A single `.db2` file can hold **multiple molecule entries**, typically one
per protomer/tautomer. Each entry has its own complete M1..M5 header
followed by its own A/B/X/R/C/S/D records. The file ends when there are
no more M1 records.

In our test set, `L93054.0.N.db2` has *three* entries, each with 49 atoms,
for 147 A records total. pyDOCK reads **only the first entry** by
breaking out of the parse loop on the second M1.

Detection of M1 vs M2..M5 inside the parser: M1's second token starts
with an alpha character (it's the `zincname` like `L93054`), while M2's
second token starts with a signed numeric (`+0.0000` etc.). See
`pyDOCK/ligand/db2.py`.

The per-pose protomer is chosen by the `mol2` header, not by file naming.
See the next section.

## `poses.mol2` — DOCK's pose output

A standard Tripos MOL2 file (`disi_pages/Mol2.txt`) with one molecule
entry per docked pose, plus a DOCK-specific `##########` comment block
written before each `@<TRIPOS>MOLECULE` section.

### The `##########` block

Format string at `dock3/src/mol2sav.f:14-26`:

```fortran
character (len=*), parameter :: MOL2A = "('##########',1x,a20,':',1x,a80)"
character (len=*), parameter :: MOL2F = "('##########',1x,a20,':',1x,f20.6)"
```

Every line is `##########  <Label>: <Value>` with the label left-padded to
20 characters. The labels DOCK writes (in order) are:

- `Name` — molecule name (`L93054`).
- `Protonation` — protonation state name (`fake` in our test set).
- `SMILES` — SMILES string.
- `Long Name`, `FlexRecCode`, `Number`, `Ligand Source File` — bookkeeping.
- `Rank`, `Setnum`, `Matchnum`, `Cloud`, `OXR`, `OXS` — search state.
- `Electrostatic`, `Gist`, `Van der Waals`, `Ligand Polar Desolv`,
  `Ligand Apolar Desolv`, `Total Strain`, `Max Strain`,
  `Receptor Desolvation`, `Receptor Hydrophobic`, `Total Energy`,
  `Ligand Charge`, `Arbitrary`, `Ligand Energy` — the scores.

pyDOCK's *reader* (`iter_poses`) captures `Name`, `Ligand Source File`, and the
five score fields (`Electrostatic`, `Van der Waals`, `Ligand Polar Desolv`,
`Ligand Apolar Desolv`, `Total Energy`) — enough to score-verify a pose;
everything else is ignored. The *writer* (`write_poses_mol2`) is the inverse and
emits **all** of these fields, reproducing this block byte-for-byte; how it
matches DOCK's fixed-format spacing is its own doc, `13`.

**`Ligand Source File` is load-bearing.** It tells the test harness which
`.db2` to load for this specific pose. The basename varies per pose
because DOCK chose a particular protomer:

```
##########   Ligand Source File: /scratch/.../L93054.0.N.db2
##########   Ligand Source File: /scratch/.../LAF73E.1.N.db2  ← note the `.1.`
```

The `.0.` vs `.1.` part is the protomer index, mapped to files like
`LAF73E.0.N.db2` and `LAF73E.1.N.db2` in `test_cases/built/<subset>/`.
pyDOCK takes `Path(reported["Ligand Source File"]).name` and loads that
exact filename.

### The xyz block

After the `##########` header, a normal MOL2 entry follows:

```
@<TRIPOS>MOLECULE
 LAF73E                fake
   49    52     0     0     0
USER_CHARGES
...
@<TRIPOS>ATOM
      1 C1     124.8976   120.6230    81.5058 C.3        1  LIG1   -0.1100
      2 C2     126.1271   119.9144    80.9982 C.2        1  LIG1    0.1000
      ...
@<TRIPOS>BOND
      1     1     2 1
      ...
```

pyDOCK's `iter_poses` (`pyDOCK/ligand/mol2.py`) accumulates the
`##########` lines into a `pending` dict, then on `@<TRIPOS>ATOM` switches
into an "in atom block" mode that collects the first 5 columns per line:
index (ignored), atom name, x, y, z. On `@<TRIPOS>BOND` (or
`@<TRIPOS>SUBSTRUCTURE`) it emits a `Pose` and resets.

### Atom ordering invariant

**The `mol2` atom block atom order matches the `db2` A-record atom
order.** This is true by construction: DOCK 3.8 emits the mol2 atom block
in the same iteration as the db2 atom list. pyDOCK's test harness asserts
this once per pose:

```python
assert (lig.atom_name == pose.atom_name).all()
```

If this ever fails on a new test set, every component score will be wrong
because the wrong charge / vdwtype / polsolv will be paired with each
xyz. This single assertion catches an entire class of bugs.

## Pointers

- pyDOCK: `pyDOCK/ligand/db2.py`, `pyDOCK/ligand/mol2.py` (`iter_poses`
  reader + `write_poses_mol2` writer — see `13`).
- DOCK 3.8: `dock3/src/db2formats.f`, `dock3/src/mol2sav.f:14-26`,
  `dock3/src/mol2write.f` (the pose-writer driver).
- DISI: `disi_pages/All About DB2 Files.txt`,
  `disi_pages/DB2 File Format.txt`, `disi_pages/Mol2.txt`.
