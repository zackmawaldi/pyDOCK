"""A docking screen: dock many ligand sources (db2 files, bundles, URLs), saving results as
each source is done, so a stopped screen can be rerun to finish it.

Sources are downloaded (and bundles extracted) a few at a time by threads, while a pool of
processes docks them, with pyDOCK (grids loaded once per process) or the Fortran DOCK
(wrapper.dock). Both give DOCK's output, OUTDOCK rows and mol2 text: when all of a source's
molecules are docked, they are appended to scores.csv.gz and poses.mol2.gz (scores only with
poses=False) and its files deleted.
"""
from __future__ import annotations

import logging
import multiprocessing
import os
import shutil
import signal
import time
import uuid
from collections import deque
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, ThreadPoolExecutor, wait
from dataclasses import dataclass, field, replace
from functools import partial
from pathlib import Path

from ..util.streaming import fetch, is_archive, is_url, read_sources, split_db2, to_source
from ..util.writer import ResultWriter
from . import wrapper
from .pyDOCK.grids import find_dockfiles

logger = logging.getLogger(__name__)

SPLIT_DB2_LARGER_THAN = 20_000_000  # bytes: a single db2 file this big is docked in pieces, in parallel


@dataclass(eq=False)
class Job:
    """Sources docked and saved together: one bundle or URL, or a batch of local db2 files."""
    sources: list
    tasks: list = field(default_factory=list)   # lists of local db2 files, docked in parallel
    labels: dict = field(default_factory=dict)  # local db2 file -> what `source` is saved as
    tmp: Path | None = None
    results: list = field(default_factory=list)  # (rows, mol2) of each task
    remaining: int = 0
    error: str | None = None


def run(dockfiles, ligands, out_dir="docking_results", *, engine="numba", indock=None, dock_exec=None,
        source="aws", outdock=False, poses=True, n_jobs=None, batch_size=16, piece_size=50, buffer=8,
        download_threads=4, retries=8) -> Path:
    """Dock every molecule of `ligands` into `dockfiles`; returns `out_dir`.

    `ligands`: sources as read by pydock.util.streaming.read_sources (files, directories,
    bundles, URLs, lists of them). `engine`: "numba" or "fortran" (`dock_exec`: which DOCK).
    `source`: fetch ZINC files from "aws" or "https" (files.docking.org). `outdock`: also write
    the results as DOCK's OUTDOCK (out_dir/OUTDOCK), for the tools that read it. `poses`: False
    saves no poses (no poses.mol2.gz; every molecule's scores are kept). `n_jobs`: docking
    processes (default: all CPUs). `batch_size`: db2 files per docking task; `piece_size`:
    molecules per piece of a large single db2 file; `buffer`: sources on disk at once.
    Rerunning with the same `out_dir` skips the sources already saved.
    """
    engine = "fortran" if dock_exec is not None else engine
    if engine not in ("numba", "fortran"):
        raise ValueError(f"unknown engine {engine!r}: use 'numba' or 'fortran'")
    dockfiles = Path(dockfiles).resolve()
    indock = Path(indock or dockfiles / "INDOCK").resolve()
    if not indock.is_file():
        raise FileNotFoundError(f"INDOCK not found: {indock}")
    found = find_dockfiles(dockfiles)  # (fail here, not in every worker)
    # SymDOCK's OUTDOCK carries a column DOCK 3.8's does not, and the writer needs to know
    # before the first row (find_dockfiles names the operator only when the dock files hold one)
    symmetric = "sym_affine_file" in found
    if engine == "fortran":
        dock_exec = str(wrapper.find_dock_exec(dock_exec))
    spec = (engine, str(dockfiles), str(indock), dock_exec, poses)
    n_jobs = n_jobs or _available_cpus()

    items = [ligands] if isinstance(ligands, (str, Path)) else list(ligands)
    sources = [to_source(s, source) if is_url(s) else s for s in read_sources(items)]
    run_info = f"engine={engine} dock_exec={dock_exec or ''} dockfiles={dockfiles} indock={indock}"
    out_dir = Path(out_dir)

    start = time.time()
    with ResultWriter(out_dir, run_info, outdock=outdock, poses=poses,
                      symmetry=symmetric) as writer:
        todo = [s for s in sources if s not in writer.done]
        logger.info(f"{len(sources):,} sources, {len(sources) - len(todo):,} already done: docking "
                    f"{len(todo):,} with {engine}, {n_jobs} at a time -> {out_dir}")
        if todo:
            tmp_root = out_dir / "_tmp"
            shutil.rmtree(tmp_root, ignore_errors=True)
            try:
                _run_jobs(_plan_jobs(todo, batch_size), writer, spec, tmp_root, n_jobs, batch_size,
                          piece_size, buffer, download_threads, retries)
            finally:
                shutil.rmtree(tmp_root, ignore_errors=True)
        writer.finish(time.time() - start)
    return out_dir


def _plan_jobs(sources, batch_size):
    """One job per bundle or URL; consecutive local db2 files in batches of `batch_size`."""
    jobs, batch = [], []
    for source in sources:
        if is_url(source) or is_archive(Path(source)):
            jobs.append(Job([source]))
        else:
            batch.append(source)
            if len(batch) == batch_size:
                jobs.append(Job(batch))
                batch = []
    if batch:
        jobs.append(Job(batch))
    return jobs


def _prepare(job, tmp_root, batch_size, piece_size, retries):
    """Get a job's db2 files onto the disk and cut them into docking tasks (in a thread)."""
    job.tmp = tmp_root / uuid.uuid4().hex[:12]
    files = []
    for i, source in enumerate(job.sources):
        for path, label in fetch(source, job.tmp / str(i), retries=retries):
            path = Path(os.path.abspath(path))
            job.labels[str(path)] = label
            files.append(path)
    if len(files) == 1 and (is_url(job.sources[0]) or files[0].stat().st_size > SPLIT_DB2_LARGER_THAN):
        pieces = [Path(os.path.abspath(p)) for p in split_db2(files[0], job.tmp / "pieces", piece_size)]
        job.labels.update({str(p): job.labels[str(files[0])] for p in pieces})
        if is_url(job.sources[0]):
            files[0].unlink()
        job.tasks = [[p] for p in pieces]
    else:
        job.tasks = [files[i:i + batch_size] for i in range(0, len(files), batch_size)]
    return job


def _run_jobs(jobs, writer, spec, tmp_root, n_jobs, batch_size, piece_size, buffer, download_threads, retries):
    queue = deque(jobs)
    fetching, docking = {}, {}  # future -> job; future -> (job, task number)
    on_disk = 0  # (jobs being fetched or docked: at most `buffer`)
    n_done = n_molecules = 0
    start = time.time()

    def finish(job):
        nonlocal on_disk, n_done, n_molecules
        if job.error:
            writer.fail(job.sources, job.error)
            logger.warning(f"failed: {', '.join(map(str, job.sources))} ({job.error})")
        else:
            for rows, mol2 in job.results:
                for row in rows:
                    row["source"] = job.labels.get(row["source"], row["source"])
                    n_molecules += row.get("rank") in (None, 1)  # (a molecule's first line)
                writer.write(rows, mol2)
            writer.commit(job.sources)
        if job.tmp is not None:
            shutil.rmtree(job.tmp, ignore_errors=True)
        on_disk -= 1
        n_done += 1
        elapsed = time.time() - start
        logger.info(f"{n_done:,}/{len(jobs):,} jobs done, {n_molecules:,} molecules "
                    f"({n_molecules / elapsed:.1f}/s)")

    fetch_pool = ThreadPoolExecutor(download_threads)
    dock_pool = ProcessPoolExecutor(n_jobs, mp_context=multiprocessing.get_context("spawn"),
                                    initializer=_init_worker, initargs=(spec,))
    try:
        while queue or fetching or docking:
            while queue and on_disk < buffer:
                job = queue.popleft()
                fetching[fetch_pool.submit(_prepare, job, tmp_root, batch_size, piece_size, retries)] = job
                on_disk += 1
            finished, _ = wait(list(fetching) + list(docking), return_when=FIRST_COMPLETED)
            for future in finished:
                if future in fetching:
                    job = fetching.pop(future)
                    try:
                        future.result()
                    except Exception as e:
                        job.error = f"{type(e).__name__}: {e}"
                    job.results = [([], "") for _ in job.tasks]
                    job.remaining = len(job.tasks)
                    if job.error or not job.tasks:
                        finish(job)
                    for i, task in enumerate(job.tasks if not job.error else []):
                        docking[dock_pool.submit(_dock_task, task)] = (job, i)
                else:
                    job, i = docking.pop(future)
                    try:
                        job.results[i] = future.result()
                    except Exception as e:
                        job.error = job.error or f"{type(e).__name__}: {e}"
                    job.remaining -= 1
                    if job.remaining == 0:
                        finish(job)
    except BaseException:
        fetch_pool.shutdown(wait=False, cancel_futures=True)
        for process in list(getattr(dock_pool, "_processes", {}).values()):
            process.terminate()
        dock_pool.shutdown(wait=False, cancel_futures=True)
        raise
    fetch_pool.shutdown()
    dock_pool.shutdown()


_DOCK = None  # (in each worker: db2 files -> (rows, mol2))


def _init_worker(spec):
    global _DOCK
    signal.signal(signal.SIGINT, signal.SIG_IGN)  # (the main process handles Ctrl-C)
    engine, dockfiles, indock, dock_exec, poses = spec
    if engine == "fortran":
        dock = partial(wrapper.dock, dockfiles, indock=indock, dock_exec=dock_exec)
        _DOCK = dock if poses else (lambda paths: (dock(paths)[0], ""))  # (DOCK writes its mol2 anyway)
    else:
        from .pyDOCK import load_dockfiles, read_indock
        _DOCK = partial(_dock_with_pydock, load_dockfiles(dockfiles, verbose=False),
                        read_indock(indock, verbose=False), poses=poses)


def _dock_task(paths):
    return _DOCK(paths)


def _dock_with_pydock(dockfiles, params, db2_files, poses=True):
    """Dock db2 files with pyDOCK, giving what wrapper.dock gives for DOCK: (rows, mol2), with
    no mol2 if not `poses`."""
    from .pyDOCK import dock_ligand, format_poses_mol2, read_db2

    rows, mol2, number = [], [], 0
    for path in db2_files:
        try:
            ligands = read_db2(Path(path))
        except Exception as e:
            rows.append({"name": Path(path).name, "source": str(path), "status": f"read_error: {type(e).__name__}: {e}"})
            continue
        for lig in ligands:
            number += 1
            try:
                result = dock_ligand(lig, dockfiles, params)
            except Exception as e:
                rows.append({"name": lig.name, "source": str(path), "status": f"error: {type(e).__name__}: {e}"})
                continue
            rows += result.outdock_rows(path, lig)
            if poses:
                written = replace(result, poses=result.poses[: params.number_write])  # (as DOCK writes)
                mol2.append(format_poses_mol2(written, lig, number=number, ligand_source_file=str(path),
                                              score_max=min(params.mol2_score_max, params.save_limit),
                                              symmetry=dockfiles.symmetry if params.sym_write_pair else None))
    return rows, "".join(mol2)


def _available_cpus():
    try:
        return len(os.sched_getaffinity(0))  # (the CPUs this process may use, e.g. under Slurm)
    except AttributeError:
        return os.cpu_count() or 1
