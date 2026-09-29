"""Files dockopt reads: tarballs of actives and decoys, db2 files and DOCK's OUTDOCK."""
from typing import Optional, Generator
import tarfile

import numpy as np
import pandas as pd

from pydock.prep.protein.common.files import File, Dir
from pydock.dock.wrapper import outdock


class TarballFile(File):
    def __init__(self, path: str, validate_existence: bool = False):
        super().__init__(path=path, validate_existence=validate_existence)

    def iterate_over_tarinfo(self) -> Generator[tarfile.TarInfo, None, None]:
        with TarballFile(self.path).open_file() as tar:
            for member in tar.getmembers():
                yield member

    def iterate_over_files_tarinfo(self, ignore_hidden_files=True) -> Generator[tarfile.TarInfo, None, None]:
        def remove_prefix(text, prefix):
            if text.startswith(prefix):
                return text[len(prefix):]
            return text

        for tarinfo in self.iterate_over_tarinfo():
            if tarinfo.isfile():
                if not (ignore_hidden_files and remove_prefix(tarinfo.name, './').startswith(".")):
                    yield tarinfo

    def extract(self, extraction_dir_path: str) -> None:
        if not self.exists:
            raise Exception(f"Tarball `{self.path}` does not exist.")

        if not Dir(extraction_dir_path).exists:
            raise Exception(f"Directory `{extraction_dir_path}` does not exist.")

        #
        with self.open_file() as tar:
            tar.extractall(path=extraction_dir_path, filter="data")


class DB2File(File):
    def __init__(self, path: str, validate_existence: bool = False):
        super().__init__(path=path, validate_existence=validate_existence)

    def get_molecule_name(self) -> Optional[str]:
        with self.open_file() as f:
            for line in f:
                columns = line.split()
                if columns[0] == "M":
                    return columns[1]
        return None


class OutdockFile(File):
    """DOCK's OUTDOCK, from the F90 fork (the default) or the classic dock64: they share the
    score columns read here (see pydock.dock.wrapper.outdock)."""

    # (column name used by dockopt, field of outdock.POSE_FIELDS)
    COLUMNS = [
        ("mol#", "mol"), ("id_num", "name"), ("flexiblecode", "flexiblecode"),
        ("matched", "matched"), ("nscored", "numscored"), ("time", "seconds"), ("hac", "hac"),
        ("setnum", "setnum"), ("matnum", "matchnum"), ("rank", "rank"), ("charge", "charge"),
        ("elect", "electrostatic"), ("gist", "gist"), ("vdW", "van_der_waals"),
        ("psol", "polar_desolv"), ("asol", "apolar_desolv"), ("tStrain", "total_strain"),
        ("mStrain", "max_strain"), ("rec_d", "receptor_desolv"), ("r_hyd", "receptor_hydrophobic"),
        ("Total", "total"),
    ]
    COLUMN_NAMES = [column for column, _ in COLUMNS]

    def __init__(self, path: str, validate_existence: bool = False):
        super().__init__(path=path, validate_existence=validate_existence)

    def get_dataframe(self):
        """One row per molecule line (values as text; NaN where a molecule got no pose), with
        the db2 file it came from."""
        File.validate_file_exists(self.path)
        with open(self.path, "r", errors="ignore") as f:
            text = f.read()
        if not outdock.is_complete(text):
            raise Exception(f"OutdockFile {self.path} does not end like a finished DOCK run, indicating a failure of some kind.")

        records = []
        for row in outdock.read_outdock(text):
            record = {"db2_file_path": row["source"]}
            for column, field in self.COLUMNS:
                record[column] = row.get(field) or np.nan
            records.append(record)
        return pd.DataFrame.from_records(records, columns=["db2_file_path"] + self.COLUMN_NAMES)
