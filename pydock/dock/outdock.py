"""DOCK's output: the OUTDOCK score lines and the poses in test.mol2.gz.

OUTDOCK is read (and written) as the classic DOCK 3.8 (dock64) writes it, which the F90 DOCK
this package ships writes too. Each molecule line becomes a dict ("row") keyed by the field names below,
the same keys pyDOCK's DockResult.outdock_rows gives, so both engines' results are saved and
compared alike. Score lines are sliced by column (the `outdockline` format of search.f90), not
split on whitespace: two fields touch (vdW and psol, r_hyd and Total), and values that do not
fit print as `*******`.
"""
from __future__ import annotations

import re
from pathlib import Path

# (field, start, end) of each column of a pose line
LINE_FIELDS = (
    ("mol", 0, 6), ("name", 7, 23), ("flexiblecode", 24, 40), ("matched", 41, 49),
    ("numscored", 50, 60), ("seconds", 61, 68), ("hac", 69, 72), ("setnum", 73, 82),
    ("matchnum", 83, 92), ("rank", 93, 99), ("charge", 102, 109), ("electrostatic", 111, 118),
    ("gist", 119, 126), ("van_der_waals", 127, 134), ("polar_desolv", 134, 141),
    ("apolar_desolv", 142, 149), ("total_strain", 150, 157), ("max_strain", 158, 165),
    ("receptor_desolv", 166, 173), ("receptor_hydrophobic", 174, 181), ("total", 181, 191),
)
POSE_LINE_LENGTH = 191
# SymDOCK writes the same line with `l-l_vdW` (the ligand's interaction with its symmetry
# mate) in place of `gist`, and one more space between vdW and psol, so everything from
# psol on sits one column later and the line is 192 wide (symdock/src/search.f:113-116,
# whose write also drops gist from the argument list). Verified against a reference OUTDOCK.
SYM_LINE_FIELDS = (
    ("mol", 0, 6), ("name", 7, 23), ("flexiblecode", 24, 40), ("matched", 41, 49),
    ("numscored", 50, 60), ("seconds", 61, 68), ("hac", 69, 72), ("setnum", 73, 82),
    ("matchnum", 83, 92), ("rank", 93, 99), ("charge", 102, 109), ("electrostatic", 111, 118),
    ("lig_lig_vdw", 119, 126), ("van_der_waals", 127, 134), ("polar_desolv", 135, 142),
    ("apolar_desolv", 143, 150), ("total_strain", 151, 158), ("max_strain", 159, 166),
    ("receptor_desolv", 167, 174), ("receptor_hydrophobic", 175, 182), ("total", 182, 192),
)
SYM_POSE_LINE_LENGTH = 192
# a molecule that got no pose (`outdockerr` format): the reason ends the line
ERROR_LINE_FIELDS = (
    ("mol", 0, 6), ("name", 7, 23), ("matched", 23, 31), ("numscored", 32, 42),
    ("seconds", 43, 50), ("status", 51, None),
)
END_MARKER = "elapsed time (sec):"  # (the last line of a finished run)
# lines naming the db2 file the following molecules come from (a long name wraps to the next line)
SOURCE_PREFIXES = ("Input ligand:", "open the file:")
SKIPPED_PREFIX = "skipping molecule:"  # (a molecule DOCK could not read)
STATUS_ALIASES = {"No viable poses.  Grids might be too small.": "no_viable_poses"}
TEXT_FIELDS = ("name", "flexiblecode", "status")
HEADER = ("  mol#           id_num     flexiblecode  matched    nscored    time hac    setnum    matnum"
          "   rank charge    elect +  gist +   vdW + psol +  asol + tStrain + mStrain + rec_d + r_hyd"
          " =    Total")
SYM_HEADER = ("  mol#           id_num     flexiblecode  matched    nscored   time hac    setnum    matnum"
              "   rank charge    elect + l-l_vdW +   vdW + psol +  asol + tStrain + mStrain + rec_d + r_hyd"
              " =    Total")


def is_complete(text: str) -> bool:
    """Whether DOCK got to the end of its run (it exits 0 even when it stops on an error)."""
    return any(line.lstrip().startswith(END_MARKER) for line in text.splitlines()[-3:])


def errors(text: str) -> list[str]:
    """DOCK's error messages in an OUTDOCK."""
    return [line.strip() for line in text.splitlines() if "ERROR --->" in line]


def read_outdock(text: str) -> list[dict]:
    """A row per molecule line of an OUTDOCK (a line per saved pose), in order.

    Pose lines give every field of LINE_FIELDS and status "ok"; molecules without a pose give
    those of ERROR_LINE_FIELDS (status is DOCK's reason, e.g. "no_match"). Values are numbers
    (None where blank or `*****`), except for the TEXT_FIELDS; `source` is the db2 file the
    molecule was read from. A molecule DOCK could not read gets a row with status "skipped",
    and a db2 file DOCK read no molecule from a row with status "no_molecules".

    A SymDOCK OUTDOCK is read too, recognised by its column header: its rows carry
    `lig_lig_vdw` and no `gist`.
    """
    rows = []
    sources = []
    source = None
    in_table = False  # (molecule lines come after the column header)
    fields, length = LINE_FIELDS, POSE_LINE_LENGTH
    wrapped = False  # (the file name is on the next line)
    for line in text.splitlines():
        stripped = line.strip()
        if stripped.startswith(SOURCE_PREFIXES) or (wrapped and stripped):
            source = stripped.split(":", 1)[1].strip() if not wrapped else stripped
            wrapped = not source
            if source and not source.endswith((".tgz", ".tar.gz", ".tar")):  # (dock64 reads into archives)
                sources.append(source)
        elif stripped.startswith("mol#"):
            in_table = True
            if "l-l_vdW" in stripped:  # SymDOCK's layout
                fields, length = SYM_LINE_FIELDS, SYM_POSE_LINE_LENGTH
        elif stripped.startswith(SKIPPED_PREFIX):
            rows.append({"name": stripped[len(SKIPPED_PREFIX):].split()[0], "source": source, "status": "skipped"})
        elif in_table and line[:6].strip().isdigit() and len(line) > 23:
            line_fields = fields if len(line) >= length else ERROR_LINE_FIELDS
            row = {name: line[start:end].strip() for name, start, end in line_fields}
            row = {name: value if name in TEXT_FIELDS else to_number(value) for name, value in row.items()}
            row["status"] = STATUS_ALIASES.get(row.get("status", "ok"), row.get("status", "ok"))
            row["source"] = source
            rows.append(row)
    read = {row["source"] for row in rows}
    rows += [{"name": Path(s).name, "source": s, "status": "no_molecules"}
             for s in dict.fromkeys(sources) if s not in read]
    return rows


def format_line(row: dict, mol: int) -> str:
    """A row as DOCK writes it in OUTDOCK (search.f90's `outdockline` and `outdockerr` formats),
    as molecule number `mol`. Values a row lacks are written as 0 (e.g. pyDOCK's gist).

    A row carrying `lig_lig_vdw` is written in SymDOCK's layout (SYM_LINE_FIELDS), to go
    under SYM_HEADER; any other row in DOCK 3.8's.
    """
    if row["status"] == "skipped":
        return f" {SKIPPED_PREFIX} {row['name']}"
    sym = row.get("lig_lig_vdw") is not None
    value = {field: row.get(field) or 0
             for field, _, _ in (SYM_LINE_FIELDS if sym else LINE_FIELDS)}
    i = lambda field, width: _fortran(f"{int(value[field]):{width}d}", width)
    f = lambda field, width=7: _fortran(f"{value[field]:{width}.2f}", width)
    name = f"{str(row['name'])[:16]:<16}"
    if row["status"] != "ok":
        status = {alias: text for text, alias in STATUS_ALIASES.items()}.get(row["status"], row["status"])
        return f"{_fortran(f'{mol:6d}', 6)} {name}{i('matched', 8)} {i('numscored', 10)} {f('seconds')} {status}"
    flexiblecode = f"{str(row.get('flexiblecode') or 1)[:16]:<16}"
    # SymDOCK writes l-l_vdW where DOCK writes gist, and puts a space before psol
    middle = (f"{f('lig_lig_vdw')} {f('van_der_waals')} " if sym
              else f"{f('gist')} {f('van_der_waals')}")
    return (f"{_fortran(f'{mol:6d}', 6)} {name} {flexiblecode} {i('matched', 8)} {i('numscored', 10)} "
            f"{f('seconds')} {i('hac', 3)} {i('setnum', 9)} {i('matchnum', 9)} {i('rank', 6)}   {f('charge')}  "
            f"{f('electrostatic')} {middle}{f('polar_desolv')} {f('apolar_desolv')} "
            f"{f('total_strain')} {f('max_strain')} {f('receptor_desolv')} {f('receptor_hydrophobic')}{f('total', 10)}")


def end_lines(seconds: float) -> str:
    """The last lines of OUTDOCK, after `seconds` of docking."""
    return f" end of file encountered\n{END_MARKER}{seconds:14.4f}  (hour):{seconds / 3600:11.4f}\n"


def _fortran(text, width):
    """A Fortran field: a number too wide for it is printed as asterisks."""
    return text if len(text) <= width else "*" * width


def to_number(text: str) -> float | int | None:
    """An OUTDOCK value as a number (None when blank or overflowed to `*****`)."""
    try:
        return int(text)
    except ValueError:
        try:
            return float(text)
        except ValueError:
            return None


_NUMBER_LINE = re.compile(r"^##########\s+Number:\s+(\d+)\s*$", re.MULTILINE)


def split_mol2(text: str) -> dict[int, str]:
    """The poses of each molecule in DOCK's mol2 output, keyed by its OUTDOCK molecule number.

    Each pose starts with a block of `##########` header lines, one of which is `Number:`.
    """
    blocks: dict[int, list[str]] = {}
    current: list[str] = []
    number = None
    for line in text.splitlines(keepends=True):
        if line.startswith("##########") and current and not current[-1].startswith("##########"):
            if number is not None:
                blocks.setdefault(number, []).extend(current)
            current, number = [], None
        match = _NUMBER_LINE.match(line)
        if match:
            number = int(match.group(1))
        current.append(line)
    if current and number is not None:
        blocks.setdefault(number, []).extend(current)
    return {n: "".join(lines) for n, lines in blocks.items()}
