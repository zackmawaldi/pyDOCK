"""Receptor matching-sphere cluster file reader.

Reference: dock3/src/clread.f. The .sph file groups spheres into `cluster`
records; DOCK docks against one cluster (normally cluster 1). Each sphere line
is parsed by clread with format ``(i5, 3f10.5, 13x, i2, i3)`` = index, x, y, z,
then (after 13 filler columns) a critical-sphere flag and the color. The radius
and critical flag are read but discarded by DOCK; we keep only xyz and color.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class MatchingSpheres:
    """Receptor matching-sphere cluster: sphere centers + chemical-matching colors."""
    xyz: np.ndarray    # (R, 3) float64 sphere centers
    color: np.ndarray  # (R,) int chemical-matching labels (0 = uncolored)


def read_matching_spheres(path: Path, cluster_idx: int = 1) -> MatchingSpheres:
    """Read one sphere cluster from a ``.sph`` file into :class:`MatchingSpheres`."""
    xyz: list[tuple[float, float, float]] = []
    color: list[int] = []
    in_cluster = False

    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("cluster"):
                # "cluster <n> number of spheres in cluster <nmax>"
                tokens = line.split()
                in_cluster = int(tokens[1]) == cluster_idx
                continue
            if not in_cluster:
                continue
            tokens = line.split()
            if len(tokens) < 5 or not tokens[0].lstrip("-").isdigit():
                continue
            # index x y z radius [crit] color ...  (color is the last field DOCK
            # keeps; clread reads it via the trailing i3 of the format).
            xyz.append((float(tokens[1]), float(tokens[2]), float(tokens[3])))
            color.append(int(tokens[-1]))

    return MatchingSpheres(
        xyz=np.asarray(xyz, dtype=np.float64),
        color=np.asarray(color, dtype=np.int64),
    )
