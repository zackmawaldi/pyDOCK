"""Cleaning of receptor and ligand PDB files (pydock.prep.protein.clean)."""
import filecmp
from pathlib import Path

from pydock.prep.protein.clean import clean_ligand, clean_receptor

TESTS_DIR = Path(__file__).resolve().parents[1]


def atom(record, serial, name, res_name, chain, res_seq, x=0.0, element="C", code=" "):
    line = (f"{record:<6}{serial:5d} {name:<4} {res_name:>3} {chain}{res_seq:4d}{code}   "
            f"{x:8.3f}{0.0:8.3f}{0.0:8.3f}{1.0:6.2f}{0.0:6.2f}          {element:>2}")
    return line + "\n"


MESSY_RECEPTOR = "".join([
    "HEADER    TEST\n",
    "REMARK   1 a remark\n",
    atom("HETATM", 1, "C", "ACE", "A", 0),
    atom("ATOM", 2, "N", "GLY", "A", 1, element="N"),
    atom("ATOM", 3, "H", "GLY", "A", 1, element="H"),
    "ANISOU    2  N   GLY A   1     1000   1000   1000      0      0      0       N\n",
    atom("ATOM", 4, "CA", "GLY", "A", 3),
    atom("ATOM", 5, "CA", "ALA", "A", 2),       # (out of order: 2 after 3)
    atom("ATOM", 6, "CA", "SER", "A", 3, code="A"),  # (insertion code)
    atom("ATOM", 7, "CA", "LEU", "A", 4),
    atom("HETATM", 8, "CA", "NMA", "A", 5),
    "TER\n",
    atom("HETATM", 9, "ZN", "ZN", "A", 101, element="ZN"),
    atom("HETATM", 10, "O", "HOH", "A", 201, element="O"),
    atom("HETATM", 11, "C1", "LIG", "A", 301),
    "CONECT    1    2\n",
    "END\n",
])


def records(path):
    return [line.rstrip("\n") for line in open(path) if line.startswith(("ATOM", "HETATM"))]


def test_clean_receptor(tmp_path):
    (tmp_path / "rec.pdb").write_text(MESSY_RECEPTOR)
    changes = clean_receptor(tmp_path / "rec.pdb", tmp_path / "out.pdb", keep_het=["ZN"])
    lines = records(tmp_path / "out.pdb")
    residues = [(line[17:20], line[21], line[22:27]) for line in lines]
    assert residues == [
        ("ACE", "A", "   0 "), ("GLY", "A", "   1 "), ("ALA", "A", "   2 "), ("GLY", "A", "   3 "),
        ("SER", "A", "   4 "), ("LEU", "A", "   5 "), ("NMA", "A", "   6 "), (" ZN", "A", " 101 "),
    ]
    assert all(line.startswith("ATOM") for line in lines[:-1]) and lines[-1].startswith("HETATM")  # caps, ZN
    assert lines[6][12:16] == " CM "  # (NMA's CA)
    assert not any(line[17:20] in ("HOH", "LIG") or line[76:78].strip() == "H" for line in lines)
    assert any("numeric order" in c for c in changes) and any("renumbered" in c for c in changes)


def test_clean_ligand(tmp_path):
    (tmp_path / "lig.pdb").write_text("".join([
        "REMARK x\n", atom("HETATM", 1, "C1", "LIG", "A", 1), atom("HETATM", 2, "H1", "LIG", "A", 1, element="H"),
    ]))
    assert clean_ligand(tmp_path / "lig.pdb", tmp_path / "out.pdb")
    assert [line[12:16].strip() for line in records(tmp_path / "out.pdb")] == ["C1"]


def test_clean_pdb_copied_as_is(tmp_path):
    """A PDB file that needs no cleaning (as the test receptor, once cleaned) is copied unchanged."""
    clean_receptor(TESTS_DIR / "rec.pdb", tmp_path / "once.pdb")
    assert clean_receptor(tmp_path / "once.pdb", tmp_path / "twice.pdb") == []
    assert filecmp.cmp(tmp_path / "once.pdb", tmp_path / "twice.pdb", shallow=False)
