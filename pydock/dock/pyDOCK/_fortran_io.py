"""Big-endian Fortran sequential unformatted record reader."""
from __future__ import annotations

import numpy as np


def read_fortran_record(f, dtype, count: int, endian: str = ">") -> np.ndarray:
    """Read one big-endian Fortran sequential-unformatted record (``count`` values)."""
    head_len = int(np.frombuffer(f.read(4), dtype=f"{endian}i4")[0])
    expected = count * np.dtype(dtype).itemsize
    if head_len != expected:
        raise ValueError(
            f"Fortran record header {head_len} != expected {expected} "
            f"(count={count}, dtype={dtype}, endian={endian!r})"
        )
    raw = f.read(head_len)
    arr_dtype = np.dtype(dtype).newbyteorder(endian)
    data = np.frombuffer(raw, dtype=arr_dtype, count=count).copy()
    tail_len = int(np.frombuffer(f.read(4), dtype=f"{endian}i4")[0])
    if tail_len != head_len:
        raise ValueError(f"Fortran record trailer {tail_len} != header {head_len}")
    return data
