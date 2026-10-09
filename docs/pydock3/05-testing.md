# Testing

```bash
pytest tests                                   # everything (blastermaster's tests: ~30 minutes)
pytest tests --ignore tests/blastermaster      # the rest (seconds)
pytest tests -m "not network"                  # without the internet (as CI runs them)
PYDOCK_TEST_DOCK64=/path/to/dock64 pytest tests/dock    # also test a classic dock64
pytest tests/blastermaster -o log_cli=true --log-cli-level=INFO   # show each step as it starts
```

## Fixtures

- `tests/rec.pdb`, `tests/xtal-lig.pdb`: SARS-CoV-2 main protease (MPro) and a crystal ligand
  (`tests/README.txt`).
- `tests/blastermaster/controls/rebuilt/<config>/`: every file a blastermaster job makes from
  them, plus `INDOCK` and the config used (`make_controls.py`). Two configurations (`CONFIGS` in
  `harness.py`):
  - `default`: the default config (thin spheres on);
  - `no_thin_spheres`: thin spheres off, which exercises the other steps (low-dielectric spheres
    from makespheres1, the no-thin-spheres electrostatics and desolvation).

  Not kept (large, and derived from kept files): the untrimmed `qnifft.electrostatics.phi` and the
  `.dx` visualization files.
- `tests/dock/data/` (`make_data.py`): public ZINC22 molecules (`ligands/`) and DOCK's output for
  them in the `default` control dock files: `reference_totals.csv` (the best pose of each
  molecule), `OUTDOCK.f90` and `test.mol2.gz.f90` (the F90 DOCK), `OUTDOCK.dock64` and
  `OUTDOCK.dock64_no_match` (a classic dock64, the second with spheres no molecule matches).

## The tests

| File | Checks |
|---|---|
| `blastermaster/test_blastermaster.py` | a whole job (`test_end_to_end`), and each step on the control files as its inputs (`test_steps_in_isolation`), against the controls |
| `dock/test_engines.py` | pyDOCK, the F90 DOCK (and dock64) against `reference_totals.csv`; `pydock.dock.run` and its resuming |
| `dock/test_outdock.py` | reading and writing OUTDOCK (both DOCKs' files read the same, rows written back as DOCK writes them) and mol2 |
| `dockopt/test_dockopt.py` | DockOpt's pieces: OUTDOCK dataframes, the local scheduler, INDOCK paths (skipped without the `dockopt` extra) |
| `prep/test_clean.py` | PDB cleaning |
| `util/` | sources and mirrors (`test_streaming.py`), the result writer (`test_writer.py`), ZINC22 queries (`test_zinc.py`; one needs the internet) |

Step isolation is what makes blastermaster's failures readable: when a program behaves
differently, only its own outputs differ, instead of everything downstream. The end-to-end test
checks that the steps fit together (file names, order, the `INDOCK` file, what `dockfiles/` holds).

`harness.py` has the helpers: `new_job` (a job from the fixtures, with a config applied),
`run_job`, `run_steps_in_isolation` (uses `load_steps()` from `blastermaster.py`) and
`is_controlled` (which files are kept).

## How files are compared

`compare.py` compares files numerically rather than byte by byte:

- **Text files**: line by line, the numbers in each line must be within tolerance, and the rest of
  the line (with numbers and whitespace taken out) must be identical. So a number's width or the
  line endings may change, but not the structure or any text.
- **Binary grids** (`vdw.vdw`, `trim.electrostatics.phi`): big-endian Fortran records; the
  records holding float32 values are compared as numbers, the others (labels) exactly.

A failure lists each differing file, e.g.
`all_spheres.sph: 64202/64202 values differ (max abs diff 0); part 219: expected b'cluster#…', got b'########'`
(values shifted, because a line appeared or vanished).

## Tolerances

Everything must match exactly, except (`TOLERANCES` in `test_blastermaster.py`):

| File | Tolerance | Why |
|---|---|---|
| `vdw.vdw` | rtol = atol = 1e-4 | float32 rounding; values span 1e-13 to 1e24 |
| `trim.electrostatics.phi` | atol = 0.02 kT/e | iterative solver with platform math functions; values span ±1000 |
| `ligand.desolv.heavy`, `.hydrogen` | atol = 0.0011 | printed with 3 decimals: 1 in the last digit |

These cover the differences between platforms. With the same compiler flags, different gcc
versions produce identical output, so on Linux the controls are reproduced exactly. Docking
scores are compared to 0.03 kcal/mol (`TOLERANCE` in `test_engines.py`).

## Updating the controls

When a change is *meant* to change blastermaster's output (a new reduce version, a bug fix in a
program, different defaults):

1. Make the change and run the tests: the failures show which files change, and by how much.
2. Look at the differences and make sure they are the intended ones.
3. Regenerate: `python tests/blastermaster/make_controls.py` (both configs, ~11 minutes), then
   `python tests/dock/make_data.py /path/to/dock64` (the docking data, made in the new controls).
   Use a Linux x86_64 build; the manylinux wheel and a local build with the same flags give
   identical results.
4. Commit the controls with a message that says why they changed.

Never regenerate controls just to make a failing test pass without understanding the difference.
