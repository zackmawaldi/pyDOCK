"""Ligand sources: local db2 files, directories, .db2.tgz bundles, and URLs of any of these.

A source is named by a local path or a URL; lists of them can be read from files of paths or
URLs, including the download scripts and lists of cartblanche, ZINC20 and ZINC15 (curl, wget,
PowerShell, URIs, AWS). ZINC is on AWS (s3://zinc3d) and mirrored at files.docking.org; either
can be used (`to_source`). s3:// URLs are fetched anonymously over HTTPS, so no AWS account or
library is needed.
"""
from __future__ import annotations

import gzip
import logging
import os
import random
import re
import shutil
import sys
import tarfile
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Callable, Iterable, TypeVar

logger = logging.getLogger(__name__)
T = TypeVar("T")

DB2_EXTENSIONS = (".db2", ".db2.gz")
ARCHIVE_EXTENSIONS = (".db2.tgz", ".tgz", ".tar.gz", ".tar")
LIGAND_EXTENSIONS = DB2_EXTENSIONS + ARCHIVE_EXTENSIONS
URL_PATTERN = re.compile(r"""(?:s3|https?)://[^\s'"<>(){}\[\],;|]+""")

# the same files on AWS and at files.docking.org: (s3 prefix, https prefix)
MIRRORS = (
    ("s3://zinc3d/zinc-22", "https://files.docking.org/zinc22/zinc-22"),  # ZINC22
    ("s3://zinc3d/tranches/", "https://files.docking.org/3D/"),  # ZINC20 / ZINC15 3D
)
USER_AGENT = "pydock (ucsf-dock)"


def is_url(source: str) -> bool:
    return str(source).startswith(("s3://", "http://", "https://"))


def is_ligand_file(name: str) -> bool:
    return str(name).split("?", 1)[0].lower().endswith(LIGAND_EXTENSIONS)


def to_source(url: str, source: str = "aws") -> str:
    """The URL of the same ZINC file on AWS ("aws": s3://zinc3d/...) or at files.docking.org
    ("https"). Other URLs are returned unchanged."""
    url = re.sub(r"^http://", "https://", url) if "files.docking.org" in url else url
    for s3_prefix, https_prefix in MIRRORS:
        if source == "aws" and url.startswith(https_prefix):
            return s3_prefix + url[len(https_prefix):]
        if source == "https" and url.startswith(s3_prefix):
            return https_prefix + url[len(s3_prefix):]
    return url


def to_https(url: str) -> str:
    """The HTTPS URL to fetch: an s3:// URL becomes its bucket's public HTTPS address."""
    if url.startswith("s3://"):
        bucket, _, key = url[len("s3://"):].partition("/")
        return f"https://{bucket}.s3.amazonaws.com/{key}"
    return url


def urls_from_text(text: str) -> list:
    """The ligand file URLs in any text (a list, or a curl/wget/PowerShell/aws script), in order."""
    urls = (url.rstrip(".:") for url in URL_PATTERN.findall(text))
    return list(dict.fromkeys(url for url in urls if is_ligand_file(url)))


def read_sources(items: Iterable[str]) -> list:
    """Expand `items` into ligand sources (local paths and URLs), in order and without repeats.

    Each item is a db2 / db2.gz / archive file, a directory (searched for those), a URL, "-"
    (a list read from standard input), or a list file: any other file, from which URLs are
    taken, and whose other lines are paths (relative to the list file's directory).
    """
    sources = []
    for item in items:
        item = str(item)
        if item == "-":
            sources += _sources_in_list(sys.stdin.read(), Path.cwd())
        elif is_url(item):
            sources.append(item)
        elif os.path.isdir(item):
            sources += sorted(str(p) for p in Path(item).rglob("*") if p.is_file() and is_ligand_file(p.name))
        elif os.path.isfile(item) and is_ligand_file(item):
            sources.append(item)
        elif os.path.isfile(item):
            sources += _sources_in_list(Path(item).read_text(errors="ignore"), Path(item).parent)
        else:
            raise FileNotFoundError(f"no such ligand file, directory or list: {item}")
    return list(dict.fromkeys(sources))


def _sources_in_list(text, base_dir):
    urls = urls_from_text(text)
    if urls:
        return urls
    paths = []
    for line in text.splitlines():
        line = line.split("#", 1)[0].strip()
        if line and is_ligand_file(line):
            path = Path(line) if Path(line).is_absolute() else base_dir / line
            paths.append(str(path))
    return paths


def source_label(source: str) -> str:
    """A short name for a source: its file name without the ligand extension."""
    name = re.split(r"[/\\]", str(source).split("?", 1)[0].rstrip("/\\"))[-1]  # (URL or local path)
    for extension in ARCHIVE_EXTENSIONS + DB2_EXTENSIONS:
        if name.lower().endswith(extension):
            return name[: -len(extension)]
    return name


def retry(fn: Callable[[], T], retries: int = 8, what: str = "") -> T:
    """Call `fn`, retrying with exponential backoff (and Retry-After) on network errors.

    Not retried: HTTP errors other than 408, 429 and 5xx (e.g. 404: the file is not there).
    """
    for attempt in range(1, retries + 1):
        try:
            return fn()
        except (urllib.error.URLError, OSError, EOFError, tarfile.TarError) as e:
            code = getattr(e, "code", None)
            if code is not None and code not in (408, 429) and code < 500:
                raise
            if attempt == retries:
                raise
            wait = min(300, 2 ** attempt) * random.uniform(1, 1.5)
            retry_after = getattr(getattr(e, "headers", None), "get", lambda _: None)("Retry-After")
            if retry_after and str(retry_after).isdigit():
                wait = max(wait, int(retry_after))
            logger.warning(f"{what or 'download'} failed ({e}); retrying in {wait:.0f} s ({attempt}/{retries})")
            time.sleep(wait)
    raise AssertionError  # (unreachable)


def download(url: str, dest: Path, retries: int = 8, timeout: float = 120) -> Path:
    """Download `url` (s3:// or http(s)://) to the file `dest`, via `dest`.part."""
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")

    def fetch():
        request = urllib.request.Request(to_https(url), headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(request, timeout=timeout) as response, open(part, "wb") as f:
            shutil.copyfileobj(response, f, 4 << 20)
            expected = response.headers.get("Content-Length")
        # (a connection closed early ends the copy without an error: check the size, and retry)
        if expected is not None and part.stat().st_size != int(expected):
            raise urllib.error.ContentTooShortError(f"got {part.stat().st_size:,} of {int(expected):,} bytes", None)
        os.replace(part, dest)
        return dest

    try:
        return retry(fetch, retries, what=f"download of {url}")
    finally:
        if part.exists():
            part.unlink()


def fetch(source: str, dest_dir: Path, retries: int = 8) -> list:
    """The db2 files of a source, as (local path, label) pairs: downloaded into `dest_dir` if
    it is a URL, and extracted there if it is an archive (then deleted, if downloaded). A db2
    file's label is the source itself; an archive member's is "<archive name>/<member name>"."""
    dest_dir = Path(dest_dir)

    def get():
        path = Path(source) if not is_url(source) else \
            download(source, dest_dir / source.split("?", 1)[0].rsplit("/", 1)[-1], retries=1)
        if not is_archive(path):
            return [(path, source)]
        members = [(member, f"{source_label(source)}/{member.name}") for member in extract_db2(path, dest_dir / "x")]
        if is_url(source):
            path.unlink()
        return members

    return retry(get, retries, what=f"download of {source}") if is_url(source) else get()


def is_archive(path: Path) -> bool:
    """Whether a file is a tar archive (some .db2.gz files are really .db2.tgz). A URL, or any
    file not on the disk, is judged by its name alone."""
    return str(path).lower().endswith(ARCHIVE_EXTENSIONS) or (
        str(path).lower().endswith(".gz") and os.path.isfile(path) and tarfile.is_tarfile(path))


def extract_db2(archive: Path, dest: Path) -> list:
    """Extract the db2 files of a tar archive into `dest`; returns their paths, in order."""
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    with tarfile.open(archive, "r:*") as tar:
        members = [m for m in tar.getmembers() if m.isfile() and m.name.lower().endswith(DB2_EXTENSIONS)]
        tar.extractall(dest, members=members, filter="data")
    return [dest / m.name for m in members]


def split_db2(path: Path, dest: Path, molecules_per_piece: int) -> list:
    """Cut a db2 file of many molecules into pieces of `molecules_per_piece` (gzipped, in
    `dest`), so the pieces can be docked in parallel. Molecules end with an `E` line."""
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if str(path).endswith(".gz") else open
    pieces, lines, count = [], [], 0

    def write_piece():
        piece = dest / f"{source_label(path)}.{len(pieces):06d}.db2.gz"
        with gzip.open(piece, "wb", compresslevel=1) as out:
            out.writelines(lines)
        pieces.append(piece)

    with opener(path, "rb") as f:
        for line in f:
            lines.append(line)
            if line[:1] == b"E":
                count += 1
                if count == molecules_per_piece:
                    write_piece()
                    lines, count = [], 0
    if any(line[:1] == b"M" for line in lines):
        write_piece()
    return pieces


def download_many(urls: Iterable[str], dest_dir, threads: int = 4, retries: int = 8) -> list:
    """Download files into `dest_dir` (skipping those already there); returns their paths.

    Files are named as in their URL; a download in progress is `<name>.part`, so a stopped
    download can be rerun to finish (the files already complete are kept)."""
    from concurrent.futures import ThreadPoolExecutor

    dest_dir = Path(dest_dir)
    dest_dir.mkdir(parents=True, exist_ok=True)
    urls = list(urls)

    def get(indexed_url):
        i, url = indexed_url
        dest = dest_dir / url.split("?", 1)[0].rsplit("/", 1)[-1]
        if dest.exists():
            return dest
        download(url, dest, retries=retries)
        logger.info(f"{i + 1}/{len(urls)} {dest.name} ({dest.stat().st_size / 1e6:.1f} MB)")
        return dest

    with ThreadPoolExecutor(threads) as pool:
        return list(pool.map(get, enumerate(urls)))
