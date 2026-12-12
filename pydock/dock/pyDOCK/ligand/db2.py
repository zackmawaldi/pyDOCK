"""db2 parser: per-atom properties plus the conformer hierarchy.

Reference: dock3/src/db2formats.f, dock3/src/db2type.f, dock3/src/ligread2.f.

Record types (first character of each line):
    M  molecule header (5 lines per entry: M1..M5)
    A  atom properties
    B  bond                                          
    X  coordnum atomnum confnum x y z                (conformer coordinate pool)
    R  rigidnum color x y z                          (rigid-fragment match spheres)
    C  confnum coordstart coordend                   (conf -> coord range)
    S  set records (two lines per set: header + conf-member list)
    E  end of entry

A db2 file may hold several stacked entries, each ended by an ``E`` record.
Each stacked entry is a separate molecule DOCK docks in turn under its own ``mol#``.
These are usually different tautomers, as different protomers live as different db2 files (I think).
``read_db2(path)`` returns ``list[Ligand]`` of every entry, in file order (always
>=1), so docking any db2 — single-molecule or stacked — is a uniform loop over the
result; a single-molecule db2 yields a 1-element list.
"""
from __future__ import annotations

import gzip
from pathlib import Path
from typing import IO, Iterator

import numpy as np

from . import Ligand


def _open_db2(path: Path) -> IO[str]:
    """Open a db2 as a text line stream, transparently gunzipping ``.db2.gz``.

    ``gzip.open`` in text mode inflates on the fly as the line iterator advances,
    so a ``.gz`` is decompressed in memory only — never staged to disk, and never
    fully buffered. Plain ``.db2`` files go through the normal ``open``. Detection
    is by extension (case-insensitive), matching how DOCK's ligand list feeds
    ``*.db2.gz`` and ``*.db2`` paths interchangeably.

    UTF-8, not the locale encoding (cp1252 on Windows, which rejects bytes a ligand builder
    can write): one stray byte in a name must not sink a file of millions, so it is replaced.
    """
    opener = gzip.open if Path(path).suffix.lower() == ".gz" else open
    return opener(path, "rt", encoding="utf-8", errors="replace")


def _is_m1(tokens: list[str]) -> bool:
    """True if this ``M`` record is the M1 header line (vs an M2.. continuation).

    Identified by shape, per db2formats.f:15-22:
      DB2M1 '(2x,a16,1x,a9,1x,i3,1x,i3,1x,i6,1x,i6,1x,i6,1x,i6,1x,i6,1x,i6)'
            -> name, protcod, then EIGHT integers = 11 whitespace tokens
      DB2M2 '(2x,f9.4,1x,f10.3,1x,f10.3,1x,f10.3,1x,f9.3)'  -> 5 floats  = 6 tokens
      DB2M3 '(2x,a78)'                                       -> free text
    Only M1 can present eight trailing integers, so that is the test.

    Do NOT test whether the name starts with a letter. ``a16`` is plain text and a
    purely numeric name is legal -- DUDE-Z AMPC names its actives ``101``, ``102``, ...
    The old ``tokens[1][0].isalpha()`` test rejected those M1 lines, so ``seen_m1``
    stayed False, ``n_atoms`` was never set, and the ligand was silently parsed with
    zero atoms and then dropped by the natmin size filter (88 AMPC ligands, including
    all 46 of its actives, came back as ``skip_size`` instead of being docked).
    """
    if len(tokens) < 11:
        return False
    for tok in tokens[3:11]:
        try:
            int(tok)
        except ValueError:
            return False
    return True


def _fixed(line: str, start: int, end: int) -> str:
    """Fortran fixed-width field ``line[start:end]`` (0-based, blanks kept).

    Used for the a9/a78 mol2-metadata fields whose leading/trailing blanks the
    writer must reproduce; unlike ``line.split()`` this preserves column layout
    and embedded spaces (e.g. multi-word long names).
    """
    return line.rstrip("\n")[start:end]


def _split_entries(path: Path) -> Iterator[list[str]]:
    """Yield the lines of each stacked entry (split on the ``E`` end record)."""
    buf: list[str] = []
    with _open_db2(path) as f:
        for line in f:
            if line[:1] == "E":
                if buf:
                    yield buf
                    buf = []
            else:
                buf.append(line)
    if buf and any(l[:1] == "M" for l in buf):
        yield buf  # tolerate a final entry with no trailing E record


def read_db2(path: Path) -> list[Ligand]:
    """Read every molecule entry in a db2 file into a ``list[Ligand]``.

    A db2 holds one or more stacked entries (each ended by an ``E`` record) and
    DOCK docks each as its own ``mol#``, so this returns them all, in file order.
    Docking any db2 — single-molecule or stacked — is then a uniform loop::

        for lig in read_db2(path):
            result = dock_ligand(lig, dockfiles, params)

    A single-molecule db2 yields a 1-element list; use ``read_db2(path)[0]`` when
    you want that one ``Ligand``.
    """
    entries = [_parse_entry(lines, path) for lines in _split_entries(path)]
    return entries or [_parse_entry([], path)]


def _parse_entry(entry_lines: list[str], path: Path) -> Ligand:
    """Parse one db2 entry's M/A/B/R/X/C/S records into a :class:`Ligand`."""
    name: str | None = None
    n_atoms = n_confs = n_sets = 0

    atom_names: list[str] = []
    sybyls: list[str] = []
    vdwtypes: list[int] = []
    charges: list[float] = []
    polsolvs: list[float] = []
    apolsolvs: list[float] = []

    # molecule metadata (M2..M5) + bonds (B records), needed only to write mol2.
    protonation: str = ""
    smiles: str = ""
    long_name: str = ""
    arbitrary: list[str] = []
    total_charge: float = 0.0
    m_index = 0                              # M-line counter past M1 (M2=1, M3=2..)
    bond_starts: list[int] = []
    bond_ends: list[int] = []
    bond_types: list[str] = []

    match_xyz: list[tuple[float, float, float]] = []
    match_color: list[int] = []

    # X records: 1-based coord index -> (atom#, x, y, z). Stored by index so the
    # C-record ranges resolve correctly even if X lines are unordered.
    coord_atom_by_id: dict[int, int] = {}
    coord_xyz_by_id: dict[int, tuple[float, float, float]] = {}

    conf_ranges: list[tuple[int, int]] = []  # (coordstart, coordend), 1-based inclusive

    set_confs: list[list[int]] = []          # per set: 1-based conf ids
    set_broken: list[int] = []               # per set: intra-ligand clash flag (0/1)
    set_total_strain: list[float] = []
    set_max_strain: list[float] = []
    members_remaining = 0                     # member S-lines left for current set
    current_confs: list[int] = []

    seen_m1 = False
    for line in entry_lines:
        if not line:
            continue
        tag = line[0:1]
        if tag == "M":
            tokens = line.split()
            if _is_m1(tokens):
                if seen_m1:
                    break  # only one entry's worth of lines expected here
                seen_m1 = True
                name = tokens[1]
                n_atoms = int(tokens[3])
                n_confs = int(tokens[6])
                n_sets = int(tokens[7])
                # protcod is a fixed-width a9 field (db2formats.f DB2M1); slice
                # by column so leading blanks are preserved for the mol2 writer.
                protonation = _fixed(line, 19, 28)
            elif seen_m1:
                # M2 = charge line, M3 = smiles, M4 = long name, M5.. = arbitrary
                # (ligread2.f:242-291). smiles/molname/arbitrary are a78 fields
                # read after a 2-char record prefix (DB2M3 = '(2x,a78)').
                m_index += 1
                if m_index == 1:
                    total_charge = float(tokens[1])
                elif m_index == 2:
                    smiles = _fixed(line, 2, 80)
                elif m_index == 3:
                    long_name = _fixed(line, 2, 80)
                else:
                    arbitrary.append(_fixed(line, 2, 80))
        elif tag == "B":
            # B: bondnum atomstart atomend bondtype (db2formats.f DB2BOND)
            tokens = line.split()
            bond_starts.append(int(tokens[2]))
            bond_ends.append(int(tokens[3]))
            bond_types.append(tokens[4] if len(tokens) > 4 else "1")
        elif tag == "A":
            if len(atom_names) >= n_atoms:
                continue
            tokens = line.split()
            atom_names.append(tokens[2])
            sybyls.append(tokens[3])
            vdwtypes.append(int(tokens[4]))
            charges.append(float(tokens[6]))
            polsolvs.append(float(tokens[7]))
            apolsolvs.append(float(tokens[8]))
        elif tag == "R":
            tokens = line.split()
            match_color.append(int(tokens[2]))
            match_xyz.append((float(tokens[3]), float(tokens[4]), float(tokens[5])))
        elif tag == "X":
            # X: coordnum atomnum confnum x y z  (db2formats.f DB2COORD)
            tokens = line.split()
            idx = int(tokens[1])
            coord_atom_by_id[idx] = int(tokens[2])  # atom number (1-based)
            coord_xyz_by_id[idx] = (float(tokens[4]), float(tokens[5]), float(tokens[6]))
        elif tag == "C":
            # C: confnum coordstart coordend
            tokens = line.split()
            conf_ranges.append((int(tokens[2]), int(tokens[3])))
        elif tag == "S":
            # Two S-line kinds (db2formats.f DB2SET1 / DB2SET2). The header
            # gives #member-lines; that many member lines follow, whose conf
            # ids concatenate into one set. A set may span several member
            # lines, so track the remaining count rather than alternating.
            tokens = line.split()
            if members_remaining == 0:
                # Header: setnum #lines #confs broken hydrogens tStrain mStrain.
                # DOCK reads the two strains as fixed-width f11.3 fields
                # (DB2SET1_S; ligread2.f:512), NOT whitespace tokens — the db2
                # writer's over-wide strain columns overflow the 11-char field,
                # so the last digit is dropped (e.g. "+2.739" -> 2.73). Reading
                # by column reproduces exactly the tStrain/mStrain DOCK reports.
                members_remaining = int(tokens[2])
                raw = line.rstrip("\n")
                # broken is the i1 field at token 4 (setnum #lines #confs broken
                # ...), present in both S-line formats (db2formats.f:42-46). It is
                # a single digit, so unlike the strains it can't overflow its
                # column — a token read is exact. Consumed by the load-time
                # clash gate (dock.py; literature/DOCK3.8_strain_and_clash_filters.md).
                set_broken.append(int(tokens[4]))
                set_total_strain.append(float(raw[24:35]))
                set_max_strain.append(float(raw[35:46]) if len(tokens) > 7 else 0.0)
                current_confs = []
            else:
                # Member: setnum linenum #confs conf1 conf2 ...
                current_confs.extend(int(t) for t in tokens[4:])
                members_remaining -= 1
                if members_remaining == 0:
                    set_confs.append(current_confs)
        # B / E and anything else: skipped.

    if not seen_m1:
        # Fail loudly instead of falling back to the filename stem. Without M1,
        # n_atoms/n_confs/n_sets stay 0, so the entry parses to zero atoms and the
        # caller's natmin filter silently discards it as `skip_size` -- data loss that
        # looks like a legitimate filter rejection. See _is_m1.
        raise ValueError(f"{path}: no M1 header record found for entry {name or '?'}")

    vdwtype = np.asarray(vdwtypes, dtype=np.int64)
    kwargs = dict(
        name=name,
        atom_name=np.asarray(atom_names),
        sybyl=np.asarray(sybyls),
        vdwtype=vdwtype,
        charge=np.asarray(charges, dtype=np.float64),
        polsolv=np.asarray(polsolvs, dtype=np.float64),
        apolsolv=np.asarray(apolsolvs, dtype=np.float64),
        protonation=protonation,
        smiles=smiles,
        long_name=long_name,
        arbitrary=tuple(arbitrary),
        total_charge=total_charge,
        bond_start=np.asarray(bond_starts, dtype=np.int64),
        bond_end=np.asarray(bond_ends, dtype=np.int64),
        bond_type=np.asarray(bond_types, dtype=object).astype(str),
    )

    if not conf_ranges:  # no hierarchy present (unexpected for docking input)
        return Ligand(**kwargs)

    n_coords = len(coord_xyz_by_id)
    coord_xyz = np.empty((n_coords, 3), dtype=np.float64)
    coord_atom = np.empty(n_coords, dtype=np.int64)
    for i in range(1, n_coords + 1):
        coord_xyz[i - 1] = coord_xyz_by_id[i]
        coord_atom[i - 1] = coord_atom_by_id[i] - 1  # -> 0-based atom index

    conf_coord = np.empty((len(conf_ranges), 2), dtype=np.int64)
    for c, (start, end) in enumerate(conf_ranges):
        conf_coord[c] = (start - 1, end)  # 0-based [start, end)

    maxlen = max(len(s) for s in set_confs)
    set_conf = np.full((len(set_confs), maxlen), -1, dtype=np.int64)
    set_conf_len = np.empty(len(set_confs), dtype=np.int64)
    for s, confs in enumerate(set_confs):
        set_conf_len[s] = len(confs)
        for j, conf_id in enumerate(confs):
            set_conf[s, j] = conf_id - 1  # -> 0-based conf id

    return Ligand(
        **kwargs,
        match_xyz=np.asarray(match_xyz, dtype=np.float64),
        match_color=np.asarray(match_color, dtype=np.int64),
        coord_xyz=coord_xyz,
        coord_atom=coord_atom,
        conf_coord=conf_coord,
        set_conf=set_conf,
        set_conf_len=set_conf_len,
        set_broken=np.asarray(set_broken, dtype=np.int64),
        set_total_strain=np.asarray(set_total_strain, dtype=np.float64),
        set_max_strain=np.asarray(set_max_strain, dtype=np.float64),
        total_heavy_atoms=int(np.count_nonzero((vdwtype != 6) & (vdwtype != 7))),
    )
