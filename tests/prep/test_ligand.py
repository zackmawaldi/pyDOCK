"""Ligand building with MolSanitizer (pydock.prep.ligand)."""
import importlib.util
import shutil

import pytest

from pydock.dock import read_db2
from pydock.prep import ligand

needs_msani = pytest.mark.skipif(importlib.util.find_spec("msani") is None,
                                 reason="needs MolSanitizer (the ligand extra)")


def entries(path):
    return [(lig.name, lig.smiles.strip()) for lig in read_db2(path)]


@needs_msani
def test_build(tmp_path):
    path = ligand.build("OC(=O)c1ccccc1", tmp_path / "lig.db2")
    assert entries(path) == [("lig", "O=C([O-])c1ccccc1")]  # (deprotonated at pH 7.4)
    assert read_db2(path)[0].total_charge == -1
    assert b"\r\n" not in path.read_bytes()  # (DOCK reads a db2 by column: CRLF skips the molecule)


@needs_msani
def test_build_as_is(tmp_path):
    """A .smi file into a .db2.gz, as given: neutral, with both stereoisomers of alanine."""
    smi = tmp_path / "in.smi"
    smi.write_text("OC(=O)c1ccccc1 benzoic\nCC(N)C(=O)O ala\n")
    path = ligand.build(smi, tmp_path / "ligs.db2.gz", as_is=True, config={"numconfs": 50})
    assert entries(path) == [("ala.1", "C[C@H](N)C(=O)O"), ("ala.2", "C[C@@H](N)C(=O)O"),
                             ("benzoic", "O=C(O)c1ccccc1")]


@needs_msani
def test_build_nothing(tmp_path):
    with pytest.raises(RuntimeError, match="INVALID SMILES"):
        ligand.build("C1CC", tmp_path / "lig.db2")
    assert not (tmp_path / "lig.db2").exists()


def test_build_errors(tmp_path, monkeypatch):
    with pytest.raises(ValueError, match="suffix"):
        ligand.build("CCO", tmp_path / "lig.pdb")
    with pytest.raises(ValueError, match="as_is"):
        ligand.build("CCO", tmp_path / "lig.db2", pH=7.0, as_is=True)
    monkeypatch.setattr(shutil, "which", lambda *args, **kwargs: None)
    with pytest.raises(ImportError, match="molsanitizer"):
        ligand.build("CCO", tmp_path / "lig.db2")
