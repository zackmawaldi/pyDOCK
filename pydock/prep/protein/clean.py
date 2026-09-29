"""Clean the receptor and ligand PDB files before blastermaster (and dockopt) use them.

What this does is what blastermaster does not: it already picks the most occupied alternate
locations, fixes chain IDs, and names HIS (HID/HIE/HIP) and CYS (CYX) from the hydrogens reduce
adds. Receptor:
  * keep only the first model's ATOM/HETATM records (drops headers, ANISOU, CONECT, TER ...)
  * drop waters and every hetero group not listed in `keep_het` (e.g. ZN, MG)
  * make ACE/NMA caps ATOM records, and name NMA's CA atom CM (DOCK's name for it)
  * drop hydrogens (reduce adds them back)
  * put residues in numeric order within each chain (else blastermaster takes a residue
    numbered lower than the one before it for the start of a new chain)
  * remove insertion codes by renumbering: 378A becomes 379 and the residues after it shift up
    by one (blastermaster only blanks the code, so 378 and 378A would become the same residue)
Ligand: keep only the first model's ATOM/HETATM records, without hydrogens.

A file that needs none of this is copied as it is.
"""
import logging
import os
import shutil
from typing import Iterable, Optional

logger = logging.getLogger(__name__)

WATERS = {"HOH", "WAT", "TIP", "TIP3", "DOD"}
CAPS = {"ACE", "NMA"}


def clean_receptor(src: str, dst: str, *, keep_het: Iterable[str] = ()) -> list:
    """Write a cleaned copy of receptor PDB `src` to `dst`; returns what was changed."""
    keep_het = {name.upper() for name in keep_het}
    records, changes = _atom_records(src)
    polymer, het, dropped = [], [], {}
    for line in records:
        res_name = line[17:20].strip()
        if _is_hydrogen(line):
            dropped["hydrogens"] = dropped.get("hydrogens", 0) + 1
        elif res_name in WATERS or (line.startswith("HETATM") and res_name not in CAPS | keep_het):
            dropped[res_name] = dropped.get(res_name, 0) + 1
        elif res_name in CAPS:
            if line.startswith("HETATM"):
                line = "ATOM  " + line[6:]
                changes.append(f"{res_name} {line[21]}{line[22:27].strip()}: HETATM -> ATOM")
            if res_name == "NMA" and line[12:16].strip() == "CA":
                line = line[:12] + " CM " + line[16:]
                changes.append(f"NMA {line[21]}{line[22:27].strip()}: atom CA -> CM")
            polymer.append(line)
        elif line.startswith("HETATM"):
            het.append(line)
        else:
            polymer.append(line)
    changes += [f"removed {n} {what}" for what, n in dropped.items()]

    residues = _residues(polymer)
    chain_order = {chain: i for i, chain in reversed(list(enumerate(r[0][21] for r in residues)))}
    in_order = sorted(residues, key=lambda r: (chain_order[r[0][21]], int(r[0][22:26]), r[0][26]))
    if in_order != residues:
        moved = [f"{r[0][21]}{r[0][22:27].strip()}" for r, s in zip(in_order, residues) if r is not s]
        changes.append(f"put residues in numeric order (moved: {', '.join(moved)})")
    polymer = _renumber_insertion_codes(in_order, changes)

    _write(src, dst, polymer + het, changes)
    return changes


def clean_ligand(src: str, dst: str) -> list:
    """Write a cleaned copy of ligand PDB `src` to `dst`; returns what was changed."""
    records, changes = _atom_records(src)
    kept = [line for line in records if not _is_hydrogen(line)]
    if len(kept) < len(records):
        changes.append(f"removed {len(records) - len(kept)} hydrogens")
    _write(src, dst, kept, changes)
    return changes


def copy_in_structures(dest_dir: str, receptor: Optional[str] = None, ligand: Optional[str] = None,
                       *, clean: bool = True, keep_het: Iterable[str] = ()) -> None:
    """Copy the receptor and ligand into `dest_dir` as rec.pdb and xtal-lig.pdb, cleaned if
    `clean`. Each defaults to the file of that name in the current directory, if there is one."""
    for src, name in ((receptor, "rec.pdb"), (ligand, "xtal-lig.pdb")):
        src = src or (name if os.path.isfile(name) else None)
        dst = os.path.join(dest_dir, name)
        if src is None:
            logger.warning(f"No {name} given: add it to {dest_dir} before running the job.")
            continue
        if os.path.exists(dst) and os.path.samefile(src, dst):
            continue
        if not clean:
            shutil.copyfile(src, dst)
            continue
        if name == "rec.pdb":
            changes = clean_receptor(src, dst, keep_het=keep_het)
        else:
            changes = clean_ligand(src, dst)
        for change in changes:
            logger.info(f"{name}: {change}")


def _atom_records(path):
    """The ATOM/HETATM lines of the first model (padded to 80 columns), and what else was dropped."""
    records, others = [], 0
    with open(path) as f:
        for line in f:
            if line.startswith("ENDMDL"):
                return records, ["kept only the first model"] + ([f"removed {others} other records"] if others else [])
            if line.startswith(("ATOM  ", "HETATM")):
                records.append(line.rstrip("\r\n").ljust(80))
            elif line.strip() and not line.startswith("MODEL"):
                others += 1
    return records, [f"removed {others} records other than ATOM/HETATM"] if others else []


def _is_hydrogen(line):
    element = line[76:78].strip()
    if element:
        return element.upper() == "H" or element.upper() == "D"
    return line[12:16].strip().lstrip("0123456789")[:1] in ("H", "D")


def _residues(lines):
    """Consecutive lines of one residue (chain, number, insertion code) grouped together."""
    residues = []
    for line in lines:
        if residues and residues[-1][0][21:27] == line[21:27]:
            residues[-1].append(line)
        else:
            residues.append([line])
    return residues


def _renumber_insertion_codes(residues, changes):
    """Give residues with an insertion code the next number, shifting the rest of the chain."""
    lines, last = [], {}
    shift = {}
    for residue in residues:
        chain, number, code = residue[0][21], int(residue[0][22:26]), residue[0][26]
        new = number + shift.get(chain, 0)
        if code != " " or (chain in last and new <= last[chain]):
            new = last.get(chain, number - 1) + 1
            shift[chain] = new - number
            changes.append(f"residue {chain}{number}{code.strip()} renumbered {new} (the rest of chain {chain} shifted by {shift[chain]})")
        last[chain] = new
        lines += [line[:22] + f"{new:4d}" + " " + line[27:] for line in residue]
    return lines


def _write(src, dst, lines, changes):
    if changes:
        with open(dst, "w") as f:
            f.writelines(line.rstrip() + "\n" for line in lines)
    elif os.path.abspath(src) != os.path.abspath(dst):
        shutil.copyfile(src, dst)
