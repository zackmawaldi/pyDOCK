"""CLI `pydock` command. Each subcommand calls the Python function of the same name:

    pydock blastermaster new|run    pydock.blastermaster.new / run
    pydock dockopt new|run          pydock.dockopt.new / run
    pydock ligand build             pydock.ligand.build
    pydock zinc query|download      pydock.zinc.query, pydock.util.streaming.download_many
    pydock dock                     pydock.dock.run
    pydock score                    pydock.dock.score_mol2
"""
import argparse
import logging
import signal
import sys

EXAMPLES = """\
examples:
  pydock blastermaster run bm --rec rec.pdb --lig xtal-lig.pdb     # dock files in bm/dockfiles
  pydock ligand build 'CC(=O)Nc1ccc(O)cc1' -o apap.db2             # protomers at pH 7.4, conformers
  pydock zinc query --hac 17 25 --logp -1 3.5 --charge 0 --in-stock -o bundles.txt
  pydock dock bm/dockfiles bundles.txt -o output/                   # download, dock, delete
  pydock dock bm/dockfiles ligands/ --engine fortran                # local db2 files, Fortran DOCK
  pydock score bm/dockfiles pose.mol2                               # score a pose as it is placed
"""


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    handler = logging.StreamHandler()
    handler.setLevel(logging.DEBUG if args.verbose else logging.INFO)  # (some modules log DEBUG)
    handler.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s", "%H:%M:%S"))
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO, handlers=[handler])
    for noisy in ("matplotlib", "numba", "PIL", "urllib3"):
        logging.getLogger(noisy).setLevel(logging.WARNING)
    signal.signal(signal.SIGTERM, _interrupt)  # (e.g. `kill`, or a cluster's time limit)
    try:
        args.func(args)
        return 0
    except KeyboardInterrupt:
        logging.error("Interrupted (rerun the same command to resume).")
        return 130
    except ImportError as e:
        logging.error(str(e), exc_info=args.verbose)
        return 1
    except Exception as e:
        logging.error(f"{type(e).__name__}: {e}", exc_info=args.verbose)
        return 1


def _interrupt(signum, frame):
    raise KeyboardInterrupt


def build_parser() -> argparse.ArgumentParser:
    from pydock import __version__

    parser = argparse.ArgumentParser(prog="pydock", description="UCSF DOCK 3.8 from Python.",
                                     epilog=EXAMPLES, formatter_class=argparse.RawDescriptionHelpFormatter)
    
    parser.add_argument("-v", "--verbose", action="store_true", help="show debugging output")
    parser.add_argument("--version", action="version", version=f"ucsf-dock {__version__}")
    commands = parser.add_subparsers(dest="command", required=True, metavar="COMMAND")

    # --- blastermaster ---
    bm = commands.add_parser("blastermaster", help="make dock files from a receptor and a ligand PDBs",
                             description="Make DOCK's dock files (grids, matching spheres, INDOCK) from a "
                                         "receptor PDB and a crystal ligand PDB file.")
    bm_commands = bm.add_subparsers(dest="action", required=True, metavar="ACTION")
    new = bm_commands.add_parser("new", help="set up a job directory (then edit its blastermaster_config.yaml)")
    new.add_argument("job_dir", nargs="?", default="blastermaster_job")
    _structure_args(new)
    new.add_argument("--overwrite", action="store_true", help="overwrite the config file of an existing job")
    new.set_defaults(func=lambda a: _print(_blastermaster().new(
        a.job_dir, a.rec, a.lig, clean=not a.no_clean, keep_het=a.keep_het, overwrite=a.overwrite)))
    run = bm_commands.add_parser("run", help="make the dock files of a job (set up first if needed)")
    run.add_argument("job_dir", nargs="?", default=".")
    _structure_args(run)
    run.add_argument("--config", help="config file to use instead of the job's blastermaster_config.yaml")
    run.set_defaults(func=lambda a: _print(_blastermaster().run(
        a.job_dir, a.rec, a.lig, config=a.config, clean=not a.no_clean, keep_het=a.keep_het)))

    # --- dockopt ---
    do = commands.add_parser("dockopt", help="optimize dock files with known actives and decoys",
                             description="Find the dock files and INDOCK parameters that best separate "
                                         "actives from decoys.")
    do_commands = do.add_subparsers(dest="action", required=True, metavar="ACTION")
    new = do_commands.add_parser("new", help="set up a job directory (then edit its dockopt_config.yaml)")
    new.add_argument("job_dir", nargs="?", default="dockopt_job")
    _structure_args(new)
    new.add_argument("--actives", help="tarball of the actives' db2 files (default: ./actives.tgz)")
    new.add_argument("--decoys", help="tarball of the decoys' db2 files (default: ./decoys.tgz)")
    new.set_defaults(func=lambda a: _print(_dockopt().new(
        a.job_dir, a.rec, a.lig, a.actives, a.decoys, clean=not a.no_clean, keep_het=a.keep_het)))
    run = do_commands.add_parser("run", help="run a job")
    run.add_argument("job_dir", nargs="?", default=".")
    run.add_argument("--scheduler", choices=("local", "slurm", "sge"), default="local",
                     help="local: dock on this machine (default); slurm/sge: submit to a cluster")
    run.add_argument("-j", "--n-jobs", type=int, default=1, help="dock files made and docking runs at a time (local)")
    run.add_argument("--dock-exec", help="DOCK executable (default: the one this package ships)")
    run.add_argument("--tmp-dir", help="for each docking run's files (default: $TMPDIR)")
    run.add_argument("--config", help="config file to use instead of the job's dockopt_config.yaml")
    run.add_argument("--max-reattempts", type=int, default=0, help="times to retry a failed docking run")
    run.add_argument("--allow-failed", action="store_true", help="carry on when docking runs fail")
    run.add_argument("--export-decoys-mol2", action="store_true", help="also keep the decoys' poses")
    run.add_argument("--delete-intermediate-files", action="store_true")
    run.add_argument("--force-redock", action="store_true")
    run.add_argument("--force-rewrite-results", action="store_true")
    run.add_argument("--force-rewrite-report", action="store_true")
    cluster = run.add_argument_group("cluster (slurm, sge)")
    cluster.add_argument("--task-timeout", type=int, metavar="MINUTES", help="time limit of each docking run")
    cluster.add_argument("--max-task-array-size", type=int, help="docking runs per array job")
    cluster.add_argument("--submit-args", help="extra arguments for sbatch / qsub")
    run.set_defaults(func=lambda a: _print(_dockopt().run(
        a.job_dir, scheduler=a.scheduler, n_jobs=a.n_jobs, dock_exec=a.dock_exec, temp_dir=a.tmp_dir,
        config=a.config, retrodock_job_max_reattempts=a.max_reattempts,
        allow_failed_retrodock_jobs=a.allow_failed, export_decoys_mol2=a.export_decoys_mol2,
        delete_intermediate_files=a.delete_intermediate_files, force_redock=a.force_redock,
        force_rewrite_results=a.force_rewrite_results, force_rewrite_report=a.force_rewrite_report,
        retrodock_job_timeout_minutes=a.task_timeout, max_task_array_size=a.max_task_array_size,
        extra_submission_cmd_params_str=a.submit_args)))

    # --- ligand ---
    lig = commands.add_parser("ligand", help="build ligands' db2 files from SMILES",
                              description="Build ligands' db2 files from SMILES with MolSanitizer.")
    lig_commands = lig.add_subparsers(dest="action", required=True, metavar="ACTION")
    b = lig_commands.add_parser("build", help="build SMILES into a db2 (or sdf, mol2) file",
                                description="Build SMILES into one db2 file: every protomer and tautomer at "
                                            "pH 7.4 and stereoisomer of unspecified stereocenters, with its "
                                            "conformers and AMSOL charges and desolvation. The settings follow "
                                            "the lab's building pipeline (pydock/prep/ligand/"
                                            "default_ligand_config.yaml); --config changes some.")
    b.add_argument("smiles", nargs="+", metavar="SMILES", help="SMILES, or a .smi file (a SMILES and a name per line)")
    b.add_argument("-o", "--output", default="ligand.db2",
                   help="output file: .db2 (default: ligand.db2), .sdf or .mol2, optionally .gz")
    b.add_argument("--name", help="name of the molecules (default: the output's name)")
    b.add_argument("--pH", type=float, help="protonation pH (default: 7.4)")
    b.add_argument("--as-is", action="store_true", help="build the SMILES as given: no neutralizing, tautomers or protonation")
    b.add_argument("--config", metavar="YAML", help="MolSanitizer settings to change (its option names)")
    b.add_argument("-j", "--n-jobs", type=int, help="processes (default: 1)")
    b.set_defaults(func=lambda a: _print(_ligand().build(
        a.smiles[0] if len(a.smiles) == 1 else a.smiles, a.output, name=a.name, pH=a.pH, as_is=a.as_is,
        config=a.config, n_jobs=a.n_jobs)))

    # --- zinc ---
    from pydock.util.zinc import ZINC22_HELP
    zinc = commands.add_parser("zinc", help="find and download ZINC22 ligands",
                               description="Find ZINC22 ligand bundles (with molecule counts and sizes) and "
                                           "download them.\n\n" + ZINC22_HELP,
                               formatter_class=argparse.RawDescriptionHelpFormatter)
    zinc_commands = zinc.add_subparsers(dest="action", required=True, metavar="ACTION")
    q = zinc_commands.add_parser("query", help="list bundles of ZINC22 matching criteria, and their estimated size",
                                 description="List bundles of ZINC22 matching criteria and show how many "
                                             "molecules and bytes it is (nothing is downloaded yet).\n\n" + ZINC22_HELP,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("--hac", type=int, nargs="+", metavar="N", help="heavy atoms: N, or MIN MAX")
    q.add_argument("--logp", type=float, nargs=2, metavar=("MIN", "MAX"), help="logP range")
    q.add_argument("--charge", nargs="+", metavar="C", help="net charges, -4 .. 4 (or letters J .. R)")
    layer = q.add_mutually_exclusive_group()
    layer.add_argument("--layer", nargs="+", metavar="L", help="layers, e.g. a g (default: all)")
    layer.add_argument("--in-stock", action="store_true", help="the in-stock layers only (a and g)")
    q.add_argument("--format", default="db2", choices=("db2", "mol2", "sdf", "pdbqt"))
    q.add_argument("--source", default="aws", choices=("aws", "https"),
                   help="URLs on AWS (s3://zinc3d, default) or files.docking.org (https://files.docking.org/3D)")
    q.add_argument("--refresh", action="store_true", help="get the molecule counts again (else cached for a week)")
    q.add_argument("-o", "--out", metavar="LIST", help="write the bundle URLs to this file")
    q.set_defaults(func=_zinc_query)
    d = zinc_commands.add_parser("download", help="download bundles (from a list, or URLs)")
    d.add_argument("sources", nargs="+", metavar="LIST_OR_URL")
    d.add_argument("-o", "--out", required=True, metavar="DIR")
    d.add_argument("--source", default="aws", choices=("aws", "https"), help="download from AWS (default) or files.docking.org")
    d.add_argument("--threads", type=int, default=4)
    d.add_argument("--retries", type=int, default=8)
    d.set_defaults(func=_zinc_download)

    # --- dock ---
    dock = commands.add_parser(
        "dock", help="dock ligands (files, bundles, URLs, lists)",
        description="Dock ligands into a receptor's dock files. LIGANDS are db2 / db2.gz files, directories, "
                    ".db2.tgz bundles, s3:// or https:// URLs, or files listing any of these (e.g. from `pydock "
                    "zinc query`, or cartblanche's, ZINC20's and ZINC15's download files). URLs are downloaded, "
                    "docked and deleted a few at a time. Results: DIR/scores.csv.gz (a row per pose) and "
                    "DIR/poses.mol2.gz (not with --no-poses); rerun the same command to resume.")
    dock.add_argument("dockfiles", help="directory of dock files, with an INDOCK")
    dock.add_argument("ligands", nargs="+")
    dock.add_argument("-o", "--out", default="docking_results", metavar="DIR")
    dock.add_argument("--indock", help="INDOCK to use (default: DOCKFILES/INDOCK)")
    dock.add_argument("--engine", choices=("numba", "fortran"), default="numba",
                      help="numba: pyDOCK (default); fortran: the DOCK executable")
    dock.add_argument("--dock-exec", help="DOCK executable, e.g. a dock64 (implies --engine fortran)")
    dock.add_argument("--source", default="aws", choices=("aws", "https"), help="get ZINC files from AWS (default) or files.docking.org")
    dock.add_argument("--outdock", action="store_true", help="also write DIR/OUTDOCK, in DOCK's own format")
    dock.add_argument("--no-poses", action="store_true", help="save scores only (no poses.mol2.gz)")
    dock.add_argument("-j", "--n-jobs", type=int, help="docking processes (default: all CPUs)")
    dock.add_argument("--batch-size", type=int, default=16, help="db2 files per docking task")
    dock.add_argument("--piece-size", type=int, default=50, help="molecules per piece of a large db2 file")
    dock.add_argument("--buffer", type=int, default=8, help="sources downloaded ahead of docking")
    dock.add_argument("--download-threads", type=int, default=4)
    dock.add_argument("--retries", type=int, default=8)
    dock.set_defaults(func=_dock)

    # --- score ---
    score = commands.add_parser(
        "score", help="score poses already placed in a mol2 (no docking)",
        description="Score the poses in a mol2 with DOCK's energy function, exactly as they are "
                    "placed: no matching, no conformer search, no minimization. DOCK scores atoms, "
                    "so each atom's vdW type, charge and desolvation are needed: they come from "
                    "DB2, or, without one, from a db2 built from the mol2's own structure with "
                    "MolSanitizer (AMSOL). A built db2 is another AMSOL run than the one the "
                    "ligand came from, so its charges differ a little (about a kcal/mol); pass the "
                    "db2 the pose was docked from to reproduce DOCK's own number.")
    score.add_argument("dockfiles", help="directory of dock files, with an INDOCK")
    score.add_argument("mol2", help="the pose(s) to score, in a .mol2 or .mol2.gz")
    score.add_argument("--db2", help="the ligand's db2 (default: build one from the mol2)")
    score.add_argument("--indock", help="INDOCK to use (default: DOCKFILES/INDOCK)")
    score.add_argument("-o", "--out", metavar="CSV", help="write the scores to this file")
    score.set_defaults(func=_score)
    return parser


def _structure_args(parser):
    parser.add_argument("--rec", metavar="PDB", help="receptor (default: ./rec.pdb)")
    parser.add_argument("--lig", metavar="PDB", help="crystal ligand (default: ./xtal-lig.pdb)")
    parser.add_argument("--keep-het", nargs="+", default=(), metavar="RES",
                        help="hetero groups to keep in the receptor, e.g. ZN MG (others and waters are removed)")
    parser.add_argument("--no-clean", action="store_true", help="use the PDB files as they are (see pydock.prep.protein.clean)")


def _blastermaster():
    from pydock.prep.protein import blastermaster
    return blastermaster


def _dockopt():
    from pydock.prep.protein import dockopt
    return dockopt


def _ligand():
    from pydock.prep import ligand
    return ligand


def _zinc_query(a):
    from pydock.util import zinc
    hac = None if a.hac is None else (a.hac[0], a.hac[-1])
    q = zinc.query(hac=hac, logp=a.logp, charge=a.charge, layers=a.layer, in_stock=a.in_stock,
                   fmt=a.format, source=a.source, refresh=a.refresh)
    print(q.summary())
    if a.out:
        q.write(a.out)
        print(f"{len(q.bundles):,} bundle URLs written to {a.out}")


def _zinc_download(a):
    from pydock.util.streaming import download_many, is_url, read_sources, to_source
    urls = [to_source(s, a.source) for s in read_sources(a.sources) if is_url(s)]
    paths = download_many(urls, a.out, threads=a.threads, retries=a.retries)
    print(f"{len(paths):,} files in {a.out}")


def _dock(a):
    from pydock.dock import run
    out = run(a.dockfiles, a.ligands, a.out, engine=a.engine, indock=a.indock, dock_exec=a.dock_exec,
              source=a.source, outdock=a.outdock, n_jobs=a.n_jobs, batch_size=a.batch_size, piece_size=a.piece_size,
              buffer=a.buffer, download_threads=a.download_threads, retries=a.retries, poses=not a.no_poses)
    print(f"Results in {out}/scores.csv.gz" + ("" if a.no_poses else f" and {out}/poses.mol2.gz"))


def _score(a):
    import csv

    from pydock.dock.pose import COLUMNS, score_mol2
    rows = score_mol2(a.dockfiles, a.mol2, a.db2, indock=a.indock)
    fixed = {"name": 16, "entry": 5, "status": 18}
    widths = {column: fixed.get(column, max(len(column), 9)) for column in COLUMNS}

    def cell(row, column):
        value = row.get(column)
        if column in fixed:
            return f"{'' if value is None else value:>{widths[column]}}"
        return " " * widths[column] if value is None else f"{value:{widths[column]}.3f}"

    print(" ".join(f"{column:>{widths[column]}}" for column in COLUMNS))
    for row in rows:
        print(" ".join(cell(row, column) for column in COLUMNS))
    if a.out:
        with open(a.out, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, COLUMNS)
            writer.writeheader()
            writer.writerows(rows)
        print(f"{len(rows):,} score(s) written to {a.out}")


def _print(value):
    print(value)


if __name__ == "__main__":
    sys.exit(main())
