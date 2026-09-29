"""ZINC22: find the ligand bundles of a chemical space, see how big it is, and download it.

    import pydock
    q = pydock.zinc.query(hac=(17, 25), logp=(-1, 3.5), charge=(-1, 0, 1), layers="ag")
    print(q.summary())           # molecules, bundles, download size
    q.write("bundles.txt")       # then: pydock dock DOCKFILES bundles.txt

See ZINC22_HELP (printed by `pydock zinc --help`) for how ZINC22 is organized.
"""
from __future__ import annotations

import gzip
import json
import logging
import os
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

from .streaming import USER_AGENT, download, retry, to_source

logger = logging.getLogger(__name__)

BUCKET = "zinc3d"
BUCKET_URL = f"https://{BUCKET}.s3.amazonaws.com"
COUNTS_URL = "https://cartblanche.docking.org/tranches/get3d"  # (what cartblanche's tranche browser shows)
CACHE_DIR = Path(os.environ.get("PYDOCK_CACHE_DIR") or Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache") / "pydock")
CACHE_DAYS = 7
CHARGES = dict(zip("JKLMNOPQR", range(-4, 5)))  # charge letter -> net charge
CHARGE_LETTERS = {charge: letter for letter, charge in CHARGES.items()}
LAYERS = "abcdefghijklmnopqrstuvwxyz"
IN_STOCK_LAYERS = "ag"
FORMATS = ("db2", "mol2", "sdf", "pdbqt")
EXTRACTED_SIZE_RATIO = 3.7  # (a db2.tgz holds plain .db2 files: about this much bigger once extracted)
S3_NAMESPACE = "{http://s3.amazonaws.com/doc/2006-03-01/}"

ZINC22_HELP = """\
ZINC22 (https://cartblanche.docking.org/tranches/3d) holds ~10 billion 3D molecules, split by
heavy atom count (HAC), calculated logP, net charge, and layer, into bundles of up to a few
thousand molecules, e.g.

    s3://zinc3d/zinc-22x/H17/H17P200/a/H17P200-N-xaa.db2.tgz
                layer  HAC  logP bin  |      charge  format

  HAC       H04 .. H49 heavy atoms (most molecules have at most 29).
  logP      P000 .. P490: logP 0.0 .. 4.9 in steps of 0.1 (P200 = 2.00 to 2.10), then P500 ..
            P900 in steps of 1; M000 = -0.99 .. 0, M100 = -1.99 .. -1, and so on down to M500.
  charge    J K L M N O P Q R  =  -4 -3 -2 -1 0 +1 +2 +3 +4  (the InChIKey letters: N is 0).
  format    db2 (for DOCK), mol2, sdf, pdbqt.
  source    AWS (s3://zinc3d, the default) or HTTPS (https://files.docking.org/zinc22/): the
            same files. No AWS account is needed.

Layers are the stages in which ZINC22 was built. Molecules are make-on-demand, except in the
two in-stock layers (--in-stock):
  a   Enamine in-stock "informer set", refreshed yearly
  g   ZINC20's in-stock "informer set"
  x   the first layer (2020)          d   additions to x (2022)       n   the largest layer (2021)
  y   delta update of May 2024        j   next delta, on y            r   next, on j
  f   next, on r (Apr 2025)           t   Enamine additions to x      u   mostly WuXi and Mcule
  b, c   H30-H49 (experimental)       e   macrocycles
  h, i, k, l, m, o, p, q, s, v   anions, zwitterions and other research sets (temporary)
Advice from the ZINC team: dock layers a and g first, as a quick test of the docking model,
then everything else. (Layer details: https://wiki.docking.org/index.php/ZINC22:Layers)

Molecule counts come from cartblanche; download sizes are exact (read from AWS); the size once
extracted is an estimate (about 3.7 times the download). Docking bundles on the fly (downloaded,
docked, deleted) never keeps more than a few of them on disk.
"""


@dataclass
class Bundle:
    url: str
    bytes: int
    molecules: float  # (estimated: the tranche's count, shared out over its bundles by size)
    layer: str
    tranche: str      # e.g. "H17P200"
    charge: int


@dataclass
class Query:
    """The bundles of a ZINC22 selection, and its size."""
    bundles: list = field(default_factory=list)
    molecules: int = 0            # (per cartblanche; 0 if its counts were not available)
    counted: bool = True

    @property
    def urls(self) -> list:
        return [b.url for b in self.bundles]

    @property
    def bytes(self) -> int:
        return sum(b.bytes for b in self.bundles)

    def write(self, path) -> None:
        """Write the bundle URLs, one per line (a list `pydock dock` and `pydock zinc download` read)."""
        Path(path).write_text("".join(f"{url}\n" for url in self.urls))

    def summary(self) -> str:
        molecules = f"{self.molecules:,} molecules" if self.counted else "molecules: not counted (cartblanche unreachable)"
        lines = [f"{len(self.bundles):,} bundles, {molecules}, {_size(self.bytes)} to download "
                 f"(~{_size(self.bytes * EXTRACTED_SIZE_RATIO)} extracted)"]
        for title, key, name in (("layer", "layer", str), ("charge", "charge", lambda c: f"{c:+d}" if c else "0")):
            rows = {}
            for b in self.bundles:
                row = rows.setdefault(getattr(b, key), [0, 0, 0.0])
                row[0] += 1
                row[1] += b.bytes
                row[2] += b.molecules
            lines.append(f"  {title:>6}  {'bundles':>8}  {'molecules':>13}  {'download':>9}")
            for value in sorted(rows):
                n, size, molecules = rows[value]
                lines.append(f"  {name(value):>6}  {n:>8,}  {round(molecules):>13,}  {_size(size):>9}")
        return "\n".join(lines)


def query(hac=None, logp=None, charge=None, layers=None, *, in_stock=False, fmt="db2",
          source="aws", refresh=False, threads=16) -> Query:
    """The ZINC22 bundles of a chemical space (all of ZINC22 for anything left as None).

    `hac`: a heavy atom count or an inclusive (min, max); `logp`: an inclusive (min, max) range
    (a logP bin is selected if it overlaps it); `charge`: net charges (-4 .. 4) or their
    letters; `layers`: layer letters, e.g. "ag" (or `in_stock`); `fmt`: db2, mol2, sdf or
    pdbqt; `source`: "aws" (s3:// URLs) or "https" (files.docking.org). Nothing is downloaded
    but the bucket's listing and cartblanche's counts (cached for a week; `refresh` to update).
    """
    hacs = _hac_range(hac)
    charges = _charges(charge)
    layers = sorted(set(IN_STOCK_LAYERS if in_stock else (layers or LAYERS)))
    if fmt not in FORMATS:
        raise ValueError(f"format must be one of {FORMATS}")

    try:
        counts = tranche_counts(refresh=refresh)
    except Exception as e:
        logger.warning(f"No molecule counts: cartblanche is unreachable ({e}). See {COUNTS_URL.replace('/get3d', '/3d')}")
        counts = None

    def selected(tranche):
        h, (low, high) = int(tranche[1:3]), logp_bin_range(tranche[3:7])
        return h in hacs and (logp is None or (low <= logp[1] and high > logp[0]))

    # the (layer, tranche) directories to list: from the counts if there are any, else from the bucket
    if counts is not None:
        directories = sorted({(layer, tranche) for (layer, tranche, letter) in counts
                              if layer in layers and letter in charges and selected(tranche)})
    else:
        def bins(layer_hac):
            layer, h = layer_hac
            _, prefixes = s3_list(f"zinc-22{layer}/H{h:02d}/", delimiter="/")
            return [(layer, p.rstrip("/").rsplit("/", 1)[-1]) for p in prefixes]
        with ThreadPoolExecutor(threads) as pool:
            found = pool.map(bins, [(layer, h) for layer in layers for h in hacs])
        directories = sorted(d for ds in found for d in ds if selected(d[1]))

    def bundles_in(directory):
        layer, tranche = directory
        keys, _ = s3_list(f"zinc-22{layer}/{tranche[:3]}/{tranche}/")
        return layer, tranche, keys

    q = Query(counted=counts is not None)
    with ThreadPoolExecutor(threads) as pool:
        for layer, tranche, keys in pool.map(bundles_in, directories):
            by_charge = {}
            for key, size in keys:
                name = key.rsplit("/", 1)[-1]
                parts = name.split("-")
                if len(parts) >= 3 and parts[1] in charges and name.endswith(f".{fmt}.tgz"):
                    by_charge.setdefault(parts[1], []).append((key, size))
            for letter, bundles in sorted(by_charge.items()):
                count = counts.get((layer, tranche, letter), 0) if counts else 0
                total = sum(size for _, size in bundles) or 1
                q.molecules += count
                q.bundles += [Bundle(to_source(f"s3://{BUCKET}/{key}", source), size, count * size / total,
                                     layer, tranche, CHARGES[letter]) for key, size in bundles]
    return q


def tranche_counts(refresh=False) -> dict:
    """(layer, tranche, charge letter) -> number of molecules, from cartblanche (cached)."""
    path = CACHE_DIR / "zinc22_3d_counts.json.gz"
    if refresh or not path.is_file() or time.time() - path.stat().st_mtime > CACHE_DAYS * 86400:
        logger.info("Getting ZINC22's molecule counts from cartblanche (~11 MB)")
        download(COUNTS_URL, path.with_suffix(".tmp"), retries=3)
        data = path.with_suffix(".tmp").read_bytes()
        json.loads(data)  # (check before caching)
        path.write_bytes(gzip.compress(data))
        path.with_suffix(".tmp").unlink()
    data = json.loads(gzip.decompress(path.read_bytes()))
    return {(t["generation"], t["h_num"] + t["p_num"], t["charge"]): t["sum"] for t in data["tranches"]}


def s3_list(prefix: str, delimiter: str | None = None) -> tuple:
    """([(key, size)], [common prefixes]) of the ZINC bucket under `prefix` (anonymous HTTPS)."""
    keys, prefixes, token = [], [], None
    while True:
        params = {"list-type": "2", "prefix": prefix}
        if delimiter:
            params["delimiter"] = delimiter
        if token:
            params["continuation-token"] = token
        url = f"{BUCKET_URL}/?{urllib.parse.urlencode(params)}"

        def get():
            request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(request, timeout=60) as response:
                return ET.fromstring(response.read())

        root = retry(get, what=f"listing of {prefix}")
        for contents in root.findall(f"{S3_NAMESPACE}Contents"):
            keys.append((contents.findtext(f"{S3_NAMESPACE}Key"), int(contents.findtext(f"{S3_NAMESPACE}Size"))))
        prefixes += [p.text for p in root.findall(f"{S3_NAMESPACE}CommonPrefixes/{S3_NAMESPACE}Prefix")]
        if root.findtext(f"{S3_NAMESPACE}IsTruncated") != "true":
            return keys, prefixes
        token = root.findtext(f"{S3_NAMESPACE}NextContinuationToken")


def logp_bin_range(label: str) -> tuple:
    """The [low, high) logP range of a bin label: P200 -> (2.0, 2.1), M100 -> (-2.0, -1.0)."""
    n = int(label[1:]) / 100
    if label[0] == "P":
        return n, (n + 0.1 if n < 5 else n + 1 if n < 9 else float("inf"))
    return (-n - 1 if n < 5 else float("-inf")), -n


def _hac_range(hac):
    if hac is None:
        return range(4, 50)
    if isinstance(hac, int):
        return range(hac, hac + 1)
    low, high = hac if len(hac) == 2 else (hac[0], hac[0])
    return range(int(low), int(high) + 1)


def _charges(charge):
    if charge is None:
        return set(CHARGES)
    charges = [charge] if isinstance(charge, (int, str)) else list(charge)
    letters = set()
    for c in charges:
        if isinstance(c, str) and c.upper() in CHARGES:
            letters.add(c.upper())
        elif int(c) in CHARGE_LETTERS:
            letters.add(CHARGE_LETTERS[int(c)])
        else:
            raise ValueError(f"charge must be -4 .. 4 (or J .. R): {c!r}")
    return letters


def _size(n) -> str:
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n < 1000 or unit == "TB":
            return f"{n:.0f} {unit}" if unit == "B" else f"{n:.1f} {unit}"
        n /= 1000


def fix_url(url: str) -> str:
    """Repair a ZINC22 URL from an old list (before the bucket's a-z subdirectories): look the
    file up in its tranche directory. Other URLs are returned unchanged."""
    if not url.startswith(f"s3://{BUCKET}/zinc-22"):
        return url
    key = url[len(f"s3://{BUCKET}/"):]
    parts = key.split("/")
    if len(parts) != 4:  # (zinc-22x/H17/H17P200/name: no subdirectory)
        return url
    keys, _ = s3_list("/".join(parts[:3]) + "/")
    for k, _size_ in keys:
        if k.endswith("/" + parts[3]):
            return f"s3://{BUCKET}/{k}"
    return url
