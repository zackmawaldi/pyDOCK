"""Ligand building: db2 files from SMILES, with MolSanitizer (protomers and tautomers at pH 7.4,
stereoisomers, conformers, AMSOL charges and desolvation).

    from pydock.prep import ligand                       # or: import pydock; pydock.ligand
    ligand.build("CC(=O)Nc1ccc(O)cc1", "apap.db2")
    ligand.build("ligands.smi", "ligands.db2.gz", n_jobs=8)  # a SMILES and a name per line
    ligand.build("OC(=O)c1ccccc1", "lig.db2", config={"numconfs": 200})

The settings are in default_ligand_config.yaml (MolSanitizer's option names; they follow the lab's
building pipeline).
MolSanitizer: https://github.com/Carlssonlab/MolSanitizer (Apache-2.0).
"""
import gzip
import logging
import os
import shutil
import subprocess
import sysconfig
import tempfile
from pathlib import Path

import yaml

logger = logging.getLogger(__name__)

DEFAULT_CONFIG = Path(__file__).with_name("default_ligand_config.yaml")
# Building a molecule as it is given: no neutralizing, tautomers or protonation. The pH options
# have to be left out of the config altogether, not set to a neutral value: MolSanitizer 0.8
# refuses a pH while protonation is off ("pH options (--pH or -r) require protonation", its
# io/parsers.py, which counts a pH in the config file as asking for one), and 0.7.4 turned
# protonation back on for any pH but 7. Leaving them out suits both.
AS_IS = {"neutralize": False, "tautomers": False, "protonation": False}
AS_IS_WITHOUT = ("pH", "pH_range")
FORMATS = ("db2", "sdf", "mol2")


def build(smiles, output="ligand.db2", *, name=None, pH=None, as_is=False, config=None, n_jobs=None) -> Path:
    """Build `smiles` (a SMILES, a list of them, or a .smi file) into `output`, whose suffix gives
    the format: .db2, .sdf or .mol2, optionally .gz. Every protomer, tautomer and stereoisomer is
    a molecule of its own in it. `name` names the molecules of SMILES strings (default: the
    output's stem). `pH` changes the protonation pH; `as_is` builds the SMILES as given (no
    neutralizing, tautomers or protonation). `config` is a YAML file or a dict of values to change
    in DEFAULT_CONFIG. Returns the output path."""
    output = Path(output)
    gz = output.suffix == ".gz"
    plain = output.with_suffix("") if gz else output
    fmt = plain.suffix.lstrip(".")
    if fmt not in FORMATS:
        raise ValueError(f"{output}: the output's suffix should be .db2, .sdf or .mol2 (optionally .gz)")
    if as_is and pH is not None:
        raise ValueError("pH is for protonating, which as_is turns off")
    msani = shutil.which("msani", path=sysconfig.get_path("scripts")) or shutil.which("msani")
    if msani is None:
        raise ImportError("Ligand building needs MolSanitizer, which ucsf-dock installs: "
                          "pip install molsanitizer")

    settings = yaml.safe_load(DEFAULT_CONFIG.read_text())
    if config is not None:
        settings.update(config if isinstance(config, dict) else yaml.safe_load(Path(config).read_text()) or {})
    if pH is not None:
        settings["pH"] = pH
    if as_is:
        settings.update(AS_IS)
        for key in AS_IS_WITHOUT:
            settings.pop(key, None)
    if n_jobs:
        settings["numcores"] = n_jobs

    with tempfile.TemporaryDirectory(prefix="pydock_ligand_") as tmp:
        tmp = Path(tmp)
        if isinstance(smiles, (str, Path)) and os.path.isfile(smiles):  # (os.path: no error for a long SMILES)
            source, what = Path(smiles).resolve(), smiles
        else:
            smiles = [smiles] if isinstance(smiles, str) else list(smiles)
            base = name or plain.stem
            names = [base] if len(smiles) == 1 else [f"{base}_{i}" for i in range(1, len(smiles) + 1)]
            source = tmp / "input.smi"
            source.write_text("".join(f"{s}\t{n}\n" for s, n in zip(smiles, names)))
            what = f"{len(smiles)} SMILES"
        (tmp / "msani.yaml").write_text(yaml.safe_dump(settings, sort_keys=False))
        logger.info(f"Building {what} with MolSanitizer")
        result = subprocess.run([msani, "-i", str(source), "--config", "msani.yaml", "--gen3d", "--format", fmt],
                                cwd=tmp, capture_output=True, text=True)
        log = "".join(p.read_text() for p in tmp.glob("*.log"))
        logger.debug(log)
        # (molecules MolSanitizer drops are warnings in its log; those it fails to build, in msani_error.err)
        problems = [line.split(" - ", 2)[-1] for line in log.splitlines() if " - WARNING - " in line or " - ERROR - " in line]
        if (tmp / "msani_error.err").exists():
            problems += [f"failed to build: {line}" for line in (tmp / "msani_error.err").read_text().splitlines()]
        built = sorted((tmp / fmt).glob(f"*.{fmt}"))
        if result.returncode or not built:
            details = "\n".join(problems) or (result.stderr or log).strip()[-2000:]
            raise RuntimeError(f"MolSanitizer built nothing (exit code {result.returncode}):\n{details}")
        for problem in problems:
            logger.warning(problem)
        output.parent.mkdir(parents=True, exist_ok=True)
        # newline="\n": DOCK reads a db2 by column and a CRLF line ending breaks it ("poorly
        # formatted line5 in ligand file", and it skips the molecule), so write the line endings
        # DOCK expects rather than the platform's, as the other files DOCK reads are written
        with (gzip.open if gz else open)(output, "wt", encoding="utf-8", newline="\n") as out:
            for path in built:
                out.write(path.read_text(encoding="utf-8", errors="replace"))
    logger.info(f"{len(built)} molecule(s) in {output}")
    return output
