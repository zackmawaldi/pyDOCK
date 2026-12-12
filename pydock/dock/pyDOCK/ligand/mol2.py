"""mol2 reader (``iter_poses``) and writer (``write_poses_mol2``).

DOCK3.8 writes a header block of "##########" comment lines before each mol2
entry containing the component scores, followed by a standard TRIPOS
MOLECULE/ATOM/BOND block. ``iter_poses`` parses that back in (capturing the
score fields used by the scoring tests); ``write_poses_mol2`` is the inverse —
it serializes a :class:`~pyDOCK.sampling.dock.DockResult` to the exact same
byte layout DOCK's ``mol2write.f`` produces, so ``dock_ligand`` output round-
trips against the reference ``poses.mol2`` files.

Reference: dock3/src/mol2write.f (field order) and dock3/src/mol2sav.f (the
Fortran format strings).
"""
from __future__ import annotations

import gzip
from pathlib import Path
from typing import TYPE_CHECKING, Iterator

import numpy as np

from . import Pose

if TYPE_CHECKING:  # avoid importing the numba-backed sampling package at read time
    from ..sampling.dock import DockedPose, DockResult
    from ..scoring import AtomScoreComponents
    from . import Ligand


_WANTED_FIELDS = (
    "Name",
    "Ligand Source File",
    "Electrostatic",
    "Van der Waals",
    "Ligand Polar Desolv",
    "Ligand Apolar Desolv",
    "Total Energy",
)
_FLOAT_FIELDS = (
    "Electrostatic",
    "Van der Waals",
    "Ligand Polar Desolv",
    "Ligand Apolar Desolv",
    "Total Energy",
)


def iter_poses(path: Path) -> Iterator[Pose]:
    """Yield each :class:`Pose` in a DOCK ``poses.mol2`` or ``.mol2.gz`` (header scores + TRIPOS atoms)."""
    opener = gzip.open if Path(path).suffix == ".gz" else open
    with opener(path, "rt") as f:
        pending: dict = {}
        in_atom_block = False
        atom_rows: list[tuple] = []
        n_atoms_expected: int | None = None

        for line in f:
            stripped = line.rstrip("\n")
            if stripped.startswith("##########"):
                # Format: '##########  Field Name:  value'
                # Split on the colon.
                try:
                    label_part, value_part = stripped[10:].split(":", 1)
                except ValueError:
                    continue
                label = label_part.strip()
                value = value_part.strip()
                if label in _WANTED_FIELDS:
                    pending[label] = value
                continue

            if stripped.startswith("@<TRIPOS>MOLECULE"):
                # Reset atom-block state.
                in_atom_block = False
                atom_rows = []
                n_atoms_expected = None
                # Next non-empty line is the molecule name, the line after has
                # counts. We let the per-line loop keep going.
                continue

            if stripped.startswith("@<TRIPOS>ATOM"):
                in_atom_block = True
                continue

            if stripped.startswith("@<TRIPOS>BOND") or stripped.startswith(
                "@<TRIPOS>SUBSTRUCTURE"
            ):
                in_atom_block = False
                # If we have enough state to emit, do so now.
                if atom_rows and pending.get("Name"):
                    yield _make_pose(pending, atom_rows)
                    pending = {}
                    atom_rows = []
                    n_atoms_expected = None
                continue

            if in_atom_block:
                tokens = stripped.split()
                if len(tokens) >= 6:
                    # idx name x y z sybyl ...
                    atom_rows.append(
                        (tokens[1], float(tokens[2]), float(tokens[3]), float(tokens[4]))
                    )

        # Tail: emit if file did not end with a section marker.
        if atom_rows and pending.get("Name"):
            yield _make_pose(pending, atom_rows)


def _make_pose(pending: dict, atom_rows: list[tuple]) -> Pose:
    """Build a :class:`Pose` from one entry's parsed score fields + atom rows."""
    name = pending["Name"]
    n = len(atom_rows)
    atom_name = np.empty(n, dtype=object)
    xyz = np.empty((n, 3), dtype=np.float64)
    for i, (nm, x, y, z) in enumerate(atom_rows):
        atom_name[i] = nm
        xyz[i, 0] = x
        xyz[i, 1] = y
        xyz[i, 2] = z
    atom_name = atom_name.astype(str)
    reported: dict = {
        k: float(pending[k]) for k in _FLOAT_FIELDS if k in pending
    }
    if "Ligand Source File" in pending:
        reported["Ligand Source File"] = pending["Ligand Source File"]
    return Pose(name=name, atom_name=atom_name, xyz=xyz, reported=reported)


# ---------------------------------------------------------------------------
# Writer — the inverse of iter_poses (mol2write.f + mol2sav.f).
#
# DOCK writes with Fortran fixed-format edit descriptors, so reproducing its
# output byte-for-byte means emulating two quirks:
#   1. ``Aw`` on a CHARACTER variable of declared length ``L``: if the field
#      width ``w`` exceeds ``L`` the value is right-justified with ``w-L``
#      leading blanks (this is why an ``a80`` write of the len-78 SMILES
#      variable gains two leading spaces); if ``w < L`` the leftmost ``w``
#      characters are taken. ``_right_justify`` implements exactly this.
#   2. gzwrite writes ``TRIM(molbuf)`` — trailing blanks are stripped.
# The declared lengths below come from dock3/src/db2type.f.
# ---------------------------------------------------------------------------

# CHARACTER declared lengths (db2type.f); ligand_source_file/pose_reccode are >=80
# so their a80 writes are left-justified (leftmost 80), unlike the len-78 M-record fields.
_LEN_REFCOD = 16
_LEN_PROTCOD = 9
_LEN_M3 = 78          # smiles / long name / arbitrary
_LEN_LONG = 255       # ligfil (Ligand Source File) and pose_reccode (FlexRecCode)
_LEN_ATOM_NAME = 4
_LEN_ATOM_TYPE = 5
_LEN_BOND_TYPE = 2


def _right_justify(content: str, width: int) -> str:
    """Fortran ``Aw`` output of a character value already at its declared length."""
    n = len(content)
    return " " * (width - n) + content if width >= n else content[:width]


def _char_field(content: str, decl_len: int, width: int) -> str:
    """``Aw`` write of a CHARACTER(len=decl_len) variable holding ``content``.

    Assignment first pads/truncates ``content`` to the declared length, then the
    edit descriptor applies (leading blanks when ``width > decl_len``).
    """
    return _right_justify(content.ljust(decl_len)[:decl_len], width)


def _comment(label: str, value: str) -> str:
    """One ``##########`` header line: ``'##########',1x,a20,':',1x,<value>``."""
    return ("##########" + " " + _right_justify(label, 20) + ":" + " " + value).rstrip(" ")


def _fmt_float(v: float) -> str:
    """MOL2F score field: ``f20.6``."""
    return f"{v:20.6f}"


def _fmt_int(v: int) -> str:
    """MOL2I field: ``i20``."""
    return f"{int(v):20d}"


def _fmt_xyz(row) -> str:
    """MOL2X3 value: ``f10.4,1x,f10.4,1x,f10.4`` (OXR/OXS)."""
    return f"{row[0]:10.4f} {row[1]:10.4f} {row[2]:10.4f}"


def _atom_line(num: int, name: str, x: float, y: float, z: float,
               atype: str, charge: float, subst: int = 1) -> str:
    """One TRIPOS ATOM row in mol2write.f's fixed-column format (MOL2ATOM).

    ``subst`` is the substructure DOCK hardcodes to 1/``LIG1``; SymDOCK's symmetry
    mate is written as 2/``LIG2`` so a viewer can pick the two copies apart.
    """
    # MOL2ATOM: 1x,i6,1x,a4,4x,3(f10.4[,1x]),1x,a5,1x,i6,2x,a4,2x,f7.4
    return (
        " " + f"{num:6d}" + " " + _char_field(name, _LEN_ATOM_NAME, 4) + "    "
        + f"{x:10.4f}" + " " + f"{y:10.4f}" + " " + f"{z:10.4f}" + " "
        + _char_field(atype, _LEN_ATOM_TYPE, 5) + " " + f"{subst:6d}" + "  " + f"LIG{subst}"
        + "  " + f"{charge:7.4f}"
    ).rstrip(" ")


def _bond_line(num: int, a: int, b: int, btype: str) -> str:
    """One TRIPOS BOND row in mol2write.f's fixed-column format (MOL2BOND)."""
    # MOL2BOND: i6,i5,i5,1x,a2
    return (
        f"{num:6d}" + f"{a:5d}" + f"{b:5d}" + " "
        + _char_field(btype, _LEN_BOND_TYPE, 2)
    ).rstrip(" ")


_ATOM_SCORE_HEADER = ("# num electro vdwattr vdwrepu polsolv apolsol "
                      "rdesolv rhydroe totalscore fullpol fullapo")


def _atom_score_lines(atom_scores: "AtomScoreComponents", lig: "Ligand") -> list[str]:
    """Per-atom score block (mol2write.f:196-214; mol2sav.f ``MOL2ASD`` format).

    One header comment then one line per atom, columns: electro, vdwattr (B),
    vdwrepu (A), polsolv, apolsol, rdesolv, rhydroe, totalscore, fullpol, fullapo
    (``'#',1x,i3,1x,7(f7.2,1x),f10.2,1x,2(f7.2,1x)``). ``rdesolv``/``rhydroe``
    (receptor desolvation / hydrophobic) are outside pyDOCK's scope, so 0.00 —
    matching the test cases where they are zero. ``fullpol``/``fullapo`` are the
    full (unoccluded) desolvation costs -polsolv/-apolsolv off the ligand.
    """
    a = atom_scores
    lines = [_ATOM_SCORE_HEADER]
    for i in range(len(lig.atom_name)):
        seven = (
            float(a.electrostatic[i]),
            float(a.van_der_waals_attractive[i]),   # vdwattr (B)
            float(a.van_der_waals_repulsive[i]),    # vdwrepu (A)
            float(a.polar_desolv[i]),
            float(a.apolar_desolv[i]),
            0.0,                                     # rdesolv (not in scope)
            0.0,                                     # rhydroe (not in scope)
        )
        line = ("# " + f"{i + 1:3d} "
                + "".join(f"{v:7.2f} " for v in seven)
                + f"{float(a.total[i]):10.2f} "
                + f"{-float(lig.polsolv[i]):7.2f} "
                + f"{-float(lig.apolsolv[i]):7.2f} ")
        lines.append(line.rstrip(" "))
    return lines


def _pose_block(pose: "DockedPose", lig: "Ligand", number: int,
                ligand_source_file: str, cloud: int, flexreccode: str,
                symmetry=None) -> list[str]:
    """The lines for one saved pose (mol2write.f, non-minimizer branch).

    With ``symmetry`` (INDOCK ``sym_write_pair``), the TRIPOS block holds the stacked
    pair instead of the one molecule: the docked copy as substructure 1, then the
    mate ``symmetry`` makes from it as substructure 2, with its bonds renumbered. The
    ``##########`` header is untouched -- it describes the docked copy, as it always has.
    """
    charge = float(lig.total_charge) if lig.total_charge is not None else 0.0
    out: list[str] = [
        _comment("Name", _char_field(lig.name, _LEN_REFCOD, 20)),
        _comment("Protonation", _char_field(lig.protonation or "", _LEN_PROTCOD, 20)),
        _comment("SMILES", _char_field(lig.smiles or "", _LEN_M3, 80)),
        _comment("Long Name", _char_field(lig.long_name or "", _LEN_M3, 80)),
        _comment("FlexRecCode", _char_field(flexreccode, _LEN_LONG, 80)),
        _comment("Number", _fmt_int(number)),
        _comment("Ligand Source File", _char_field(ligand_source_file, _LEN_LONG, 80)),
        _comment("Rank", _fmt_int(pose.rank)),
        _comment("Setnum", _fmt_int(pose.setnum)),
        _comment("Matchnum", _fmt_int(pose.matchnum)),
    ]
    # OXR (receptor) then OXS (ligand) spheres. mol2write.f hardcodes 4 rows;
    # the test INDOCKs use nodes_maximum 4, so matched_rec/lig_spheres carry 4 rows.
    for i in range(min(4, pose.matched_rec_spheres.shape[0])):
        out.append(_comment("OXR", _fmt_xyz(pose.matched_rec_spheres[i])))
    for i in range(min(4, pose.matched_lig_spheres.shape[0])):
        out.append(_comment("OXS", _fmt_xyz(pose.matched_lig_spheres[i])))
    out += [
        _comment("Cloud", _fmt_int(cloud)),
        _comment("Electrostatic", _fmt_float(pose.electrostatic)),
        _comment("Gist", _fmt_float(0.0)),                       # not in scope
        _comment("Van der Waals", _fmt_float(pose.van_der_waals)),
        _comment("Ligand Polar Desolv", _fmt_float(pose.polar_desolv)),
        _comment("Ligand Apolar Desolv", _fmt_float(pose.apolar_desolv)),
        _comment("Total Strain", _fmt_float(pose.total_strain)),
        _comment("Max Strain", _fmt_float(pose.max_strain)),
        _comment("Receptor Desolvation", _fmt_float(0.0)),       # not in scope
        _comment("Receptor Hydrophobic", _fmt_float(0.0)),       # not in scope
    ]
    # SymDOCK adds one line here (mol2write.f:185-187); plain DOCK 3.8 has none, and a
    # pose without an operator carries lig_lig_vdw = None, so the layout stays DOCK's.
    if pose.lig_lig_vdw is not None:
        out.append(_comment("Lig-Lig vdW", _fmt_float(pose.lig_lig_vdw)))
    out += [
        _comment("Total Energy", _fmt_float(pose.total)),
        _comment("Ligand Charge", _fmt_float(charge)),
    ]
    for arb in (lig.arbitrary or ()):
        out.append(_comment("Arbitrary", _char_field(arb, _LEN_M3, 80)))
    # Ligand Energy = db2 set internal energy; internal_scale is 0 in scope.
    out.append(_comment("Ligand Energy", _fmt_float(0.0)))

    # Per-atom score breakdown (INDOCK per_atom_scores) — written right after
    # Ligand Energy, before the TRIPOS block (mol2write.f:196). Present only when
    # dock_ligand attached it (params.per_atom_scores on); otherwise skipped.
    if pose.atom_scores is not None:
        out += _atom_score_lines(pose.atom_scores, lig)

    # TRIPOS block. MOL2C = a17,1x,a9 ; MOL2I5 = 5 x (i5[,1x]).
    n_atoms = len(lig.atom_name)
    n_bonds = 0 if lig.bond_start is None else len(lig.bond_start)
    # one copy, or the stacked pair: the mate's atoms follow the ligand's, numbered on
    # from it, so the counts line and the bond rows just scale.
    copies = 2 if symmetry is not None else 1
    out += [
        "",
        "@<TRIPOS>MOLECULE",
        (_char_field(lig.name, _LEN_REFCOD, 17) + " "
         + _char_field(lig.protonation or "", _LEN_PROTCOD, 9)).rstrip(" "),
        f"{copies * n_atoms:5d} {copies * n_bonds:5d} {int(charge):5d} {0:5d} {0:5d}",
        "", "", "",
        "@<TRIPOS>ATOM",
    ]
    xyz = pose.xyz if symmetry is None else np.vstack((pose.xyz, symmetry.apply(pose.xyz)))
    for c in range(copies):
        for i in range(n_atoms):
            x, y, z = xyz[c * n_atoms + i]
            out.append(_atom_line(c * n_atoms + i + 1, str(lig.atom_name[i]), x, y, z,
                                  str(lig.sybyl[i]), float(lig.charge[i]), subst=c + 1))
    out.append("@<TRIPOS>BOND")
    for c in range(copies):
        for j in range(n_bonds):
            out.append(_bond_line(c * n_bonds + j + 1,
                                  c * n_atoms + int(lig.bond_start[j]),
                                  c * n_atoms + int(lig.bond_end[j]), str(lig.bond_type[j])))
    return out


def format_poses_mol2(result: "DockResult", lig: "Ligand", *,
                      number: int = 1, ligand_source_file: str = "",
                      cloud: int = 1, flexreccode: str = "1",
                      score_max: float | None = None, symmetry=None) -> str:
    """The saved poses of ``result`` as text in DOCK's mol2 format (see :func:`write_poses_mol2`).

    Use it to append many ligands' poses to one open file, e.g. in a screen.
    """
    lines: list[str] = []
    for pose in result.poses:
        if score_max is not None and not pose.total < score_max:
            continue
        lines += _pose_block(pose, lig, number, ligand_source_file, cloud,
                             flexreccode, symmetry)
    return "\n".join(lines) + ("\n" if lines else "")


def write_poses_mol2(path, result: "DockResult", lig: "Ligand", *,
                     number: int = 1, ligand_source_file: str = "",
                     cloud: int = 1, flexreccode: str = "1",
                     score_max: float | None = None, symmetry=None) -> None:
    """Write the saved poses of ``result`` to ``path`` in DOCK's mol2 format.

    ``result`` is a :class:`~pyDOCK.sampling.dock.DockResult` from ``dock_ligand``
    and ``lig`` the :class:`~pyDOCK.ligand.Ligand` it was docked from (needed for
    atom names/types/charges, bonds, and the M-record metadata). Poses are
    written best-first in the order ``result.poses`` already holds.

    The output reproduces ``mol2write.f`` byte-for-byte for the in-scope score
    terms (Gist / Receptor Desolvation / Receptor Hydrophobic / Ligand Energy
    are zero — see the package README's roadmap). ``number`` (this ligand's
    index in a batch run), ``ligand_source_file`` (the input db2 path),
    ``cloud`` and ``flexreccode`` are run-context fields DOCK records verbatim;
    they default to the single-ligand, single-receptor case.

    ``score_max`` mirrors INDOCK's ``mol2_score_maximum`` (``DockParams.mol2_score_max``):
    when given, only poses with ``Total < score_max`` are written, which is the
    subset DOCK actually puts in ``poses.mol2``. Left ``None``, every saved pose
    is written. Because poses are ranked by Total, the kept poses are always the
    top-``k`` prefix, so their ``Rank`` fields stay consecutive from 1.

    ``symmetry`` (a :class:`~pyDOCK.grids.symmetry.Symmetry`, INDOCK ``sym_write_pair``)
    writes each entry as the stacked pair -- the docked molecule as substructure ``LIG1``
    and the mate the operator makes as ``LIG2``, in one MOLECULE record of 2N atoms --
    instead of the molecule alone. Scores and ranking are unaffected.

    If ``path`` ends in ``.gz`` the file is gzip-compressed (as DOCK writes it).
    """
    text = format_poses_mol2(result, lig, number=number, ligand_source_file=ligand_source_file,
                             cloud=cloud, flexreccode=flexreccode, score_max=score_max,
                             symmetry=symmetry)

    path = Path(path)
    if path.suffix == ".gz":
        with gzip.open(path, "wt", newline="\n", encoding="utf-8") as f:
            f.write(text)
    else:
        with open(path, "w", newline="\n", encoding="utf-8") as f:
            f.write(text)
