"""Scoring a retrospective docking run: actives vs. decoys (what dockopt optimizes)."""
import os
import logging
from typing import Tuple, Optional
import collections

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import gaussian_kde

from pydock.prep.protein.dockopt.files import OutdockFile
from pydock.prep.protein.dockopt.criterion.enrichment.roc import ROC
from pydock.prep.protein.dockopt.jobs import JobSubmissionResult

#
logger = logging.getLogger(__name__)
logger.setLevel(logging.DEBUG)


#
NORMALIZED_LOG_AUC_FILE_NAME = "normalized_log_auc"
ROC_PLOT_FILE_NAME = "roc.png"
ENERGY_TERMS_PLOT_FILE_NAME = "energy.png"
CHARGE_PLOT_FILE_NAME = "charge.png"


BINARY_CLASS_COLOR_PALETTE = collections.OrderedDict({
    "active": "#686de0",
    "decoy": "#eb4d4b",
})


# TODO: add this as a decorator of `submit` method of `DockoptJob`
def log_job_submission_result(job, submission_result, procs):
    if submission_result is JobSubmissionResult.SUCCESS:
        logger.info(f"Job '{job.name}' successfully submitted.")
    elif submission_result is JobSubmissionResult.FAILED:
        for proc in procs:
            raise Exception(
                f"Job submission failed for '{job.name}' due to error: {proc.stderr}"
            )
    elif submission_result is JobSubmissionResult.SKIPPED_BECAUSE_ALREADY_COMPLETE:
        logger.info(
            f"Job submission skipped for '{job.name}' since all its OUTDOCK files already exist."
        )
    elif submission_result is JobSubmissionResult.SKIPPED_BECAUSE_STILL_ON_JOB_SCHEDULER_QUEUE:
        logger.info(
            f"Job submission skipped for '{job.name}' since it is still running from a previous submission."
        )
    else:
        raise Exception(f"Unrecognized JobSubmissionResult: {submission_result}")


def str_to_float(s, alternative_if_uncastable=np.nan):
    """cast numerical fields as float"""

    try:
        result = float(s)
    except ValueError:
        result = alternative_if_uncastable
    return result


def get_results_dataframe_from_actives_job_and_decoys_job_outdock_files(
    actives_outdock_file_path, decoys_outdock_file_path
):
    """build dataframe of docking results from outdock files"""

    #
    actives_outdock_file = OutdockFile(actives_outdock_file_path)
    decoys_outdock_file = OutdockFile(decoys_outdock_file_path)

    #
    actives_outdock_df = actives_outdock_file.get_dataframe()
    decoys_outdock_df = decoys_outdock_file.get_dataframe()

    # set is_active column based on outdock file
    actives_outdock_df["is_active"] = [1 for _ in range(len(actives_outdock_df))]
    decoys_outdock_df["is_active"] = [0 for _ in range(len(decoys_outdock_df))]

    # set class_label column based on outdock file
    actives_outdock_df["class_label"] = [
        "active" for _ in range(len(actives_outdock_df))
    ]
    decoys_outdock_df["class_label"] = [
        "decoy" for _ in range(len(decoys_outdock_df))
    ]

    # build dataframe of docking results from outdock files
    df = pd.DataFrame()
    df = pd.concat([df, actives_outdock_df], ignore_index=True)
    df = pd.concat([df, decoys_outdock_df], ignore_index=True)

    # replace relevant str columns with float equivalents & change column names
    for old_col, new_col in [
        ("Total", "total_energy"),
        ("elect", "electrostatic_energy"),
        ("vdW", "vdw_energy"),
        ("psol", "polar_desolvation_energy"),
        ("asol", "apolar_desolvation_energy"),
        ("charge", "charge"),
    ]:
        df[new_col] = df[old_col].apply(lambda s: str_to_float(s))
        if new_col != old_col:
            df = df.drop(old_col, axis=1)

    #
    df["total_energy"] = df["total_energy"].astype(float)

    return df


def sort_by_energy_and_drop_duplicate_molecules(df: pd.DataFrame):
    # sort dataframe by total energy score
    df = df.sort_values(
        by=["total_energy", "is_active"], na_position="last", ignore_index=True
    )  # sorting secondarily by 'is_active' (0 or 1) ensures that decoys are ranked before actives in case they have the same exact score (pessimistic approach)
    df = df.drop_duplicates(
        subset=["id_num"],  # TODO: change ridiculous `id_num` to `molecule_id` or something actually sensible
        keep="first",
        ignore_index=True,
    )

    return df


def make_ridgeline_plot_of_energy_terms(
        df: pd.DataFrame,
        save_path: Optional[str] = None,
        title: Optional[str] = None,
        figsize: Tuple[int, int] = (8, 8),
        dpi: int = 300,
        alpha: float = 0.8,
) -> Tuple[plt.Figure, plt.Axes]:
    """make ridgeline plot of energy terms"""

    #
    if save_path is None:
        save_path = ENERGY_TERMS_PLOT_FILE_NAME

    #
    if title is None:
        title = "Distributions of Energy Terms (Actives vs. Decoys)"

    #
    columns = [
        "total_energy",
        "electrostatic_energy",
        "vdw_energy",
        "polar_desolvation_energy",
        "apolar_desolvation_energy",
    ]

    # one row per energy term, the actives' and decoys' densities on a shared x axis
    fig, axes = plt.subplots(len(columns), 1, figsize=figsize, sharex=True)
    values = {col: df[col].apply(str_to_float).to_numpy(dtype=float) for col in columns}
    finite = np.concatenate([v[np.isfinite(v)] for v in values.values()])
    grid = np.linspace(finite.min(), finite.max(), 400) if finite.size else np.zeros(1)
    is_active = df["is_active"].to_numpy() == 1
    for ax, col in zip(axes, columns):
        for label, mask in (("active", is_active), ("decoy", ~is_active)):
            x = values[col][mask]
            x = x[np.isfinite(x)]
            if x.size > 1 and np.ptp(x) > 0:
                ax.fill_between(grid, gaussian_kde(x)(grid), alpha=alpha, label=label,
                                color=BINARY_CLASS_COLOR_PALETTE[label])
        ax.set_ylabel(col, rotation=0, ha="right")
        ax.set_yticks([])
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
    axes[0].legend(loc="upper right")
    axes[-1].set_xlabel("Δ Energy (kcal/mol)")  # (on the last subplot, so it appears at the bottom)
    fig.suptitle(title)
    try:
        plt.tight_layout()
    except UserWarning:
        pass
    plt.savefig(save_path, dpi=dpi, bbox_inches='tight')
    plt.close(fig)

    return fig, axes


def make_split_violin_plot_of_charge(
        df: pd.DataFrame,
        save_path: Optional[str] = None,
        title: Optional[str] = None,
        figsize: Tuple[int, int] = (8, 8),
        dpi: int = 300,
) -> Tuple[plt.Figure, plt.Axes]:
    """make split violin plot of charge"""

    #
    if save_path is None:
        save_path = CHARGE_PLOT_FILE_NAME

    #
    if title is None:
        title = 'Distributions of Charge (Actives vs. Decoys)'

    #
    fig, ax = plt.subplots(figsize=figsize)
    c = sns.color_palette(
        palette=[BINARY_CLASS_COLOR_PALETTE['active'], BINARY_CLASS_COLOR_PALETTE['decoy']],
        n_colors=2,
    )
    palette = {'active': c[0], 'decoy': c[1]}
    sns.violinplot(
        data=df,
        x="charge",
        y="total_energy",
        split=True,
        hue="class_label",
        inner="quartile",
        palette=palette,
    )
    plt.title(title)
    try:
        plt.tight_layout()
    except UserWarning:
        pass
    plt.savefig(save_path, dpi=dpi, bbox_inches='tight')
    plt.close(fig)

    return fig, ax


def process_retrodock_job_results(
        actives_outdock_file_path: str,
        decoys_outdock_file_path: str,
        save_dir_path: str,
):
    """process retrodock job results"""

    # set save file paths
    normalized_log_auc_save_path = os.path.join(save_dir_path, NORMALIZED_LOG_AUC_FILE_NAME)
    roc_plot_save_path = os.path.join(save_dir_path, ROC_PLOT_FILE_NAME)
    energy_terms_plot_save_path = os.path.join(save_dir_path, ENERGY_TERMS_PLOT_FILE_NAME)
    charge_plot_save_path = os.path.join(save_dir_path, CHARGE_PLOT_FILE_NAME)

    # load results
    df = get_results_dataframe_from_actives_job_and_decoys_job_outdock_files(
        actives_outdock_file_path,
        decoys_outdock_file_path,
    )

    # sort dataframe by total energy score and drop duplicate molecules
    df = sort_by_energy_and_drop_duplicate_molecules(df)

    # calculate ROC
    roc = ROC(booleans=df["is_active"].astype(bool))
    with open(normalized_log_auc_save_path, "w") as f:
        f.write(f"{roc.normalized_log_auc}\n")

    # make plots
    roc.plot(save_path=roc_plot_save_path)
    make_ridgeline_plot_of_energy_terms(df, save_path=energy_terms_plot_save_path)
    make_split_violin_plot_of_charge(df, save_path=charge_plot_save_path)
