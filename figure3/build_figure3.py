import os
import logging
import pandas as pd
import numpy as np
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns


# =========================================================
# 0. Logging
# =========================================================
RUN_LOG = "figure3_run.log"
ERROR_LOG = "figure3_error.log"


def setup_logger():
    """Set up run and error loggers in the current directory."""
    logger = logging.getLogger("figure3_logger")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()

    run_handler = logging.FileHandler(RUN_LOG, mode="w")
    run_handler.setLevel(logging.INFO)
    run_handler.setFormatter(logging.Formatter("[%(asctime)s] %(message)s"))

    error_handler = logging.FileHandler(ERROR_LOG, mode="w")
    error_handler.setLevel(logging.WARNING)
    error_handler.setFormatter(
        logging.Formatter("[%(asctime)s] [%(levelname)s] %(message)s")
    )

    logger.addHandler(run_handler)
    logger.addHandler(error_handler)

    return logger


logger = setup_logger()


def log_info(message):
    """Write an informational message to the run log and stdout."""
    logger.info(message)
    print(message, flush=True)


def log_warning(message):
    """Write a warning message to the error log and stdout."""
    logger.warning(message)
    print(f"[WARN] {message}", flush=True)


# =========================================================
# 1. Configuration
# =========================================================
INPUT_CSV = "../table2_S1/all_subjects_dkt_roi_metrics.csv"
OUTPUT_PATH = "./Figure3_Global_Assessment_140mm_300dpi.png"

FIGURE_WIDTH_MM = 140.0
FIGURE_HEIGHT_MM = 80.0
DPI = 300

mm_to_inch = 1 / 25.4
figure_width = FIGURE_WIDTH_MM * mm_to_inch
figure_height = FIGURE_HEIGHT_MM * mm_to_inch

PROPOSED = "LogHybrid"

ORDER_METHODS = [
    "LogHybrid",
    "FastSurfer",
    "FS7",
    "FS6",
]

DRAW_ORDER = [
    "FastSurfer",
    "FS7",
    "FS6",
    "LogHybrid",
]

LABELS = {
    "LogHybrid": "LogHybrid",
    "FastSurfer": "FastSurfer",
    "FS7": "FS7",
    "FS6": "FS6",
}

ORDER_LABELS = [LABELS[m] for m in ORDER_METHODS]

COLORS = {
    "LogHybrid": "#e67e22",
    "FastSurfer": "#2ecc71",
    "FS7": "#3498db",
    "FS6": "#9b59b6",
}

palette_labeled = {
    LABELS[m]: COLORS[m]
    for m in ORDER_METHODS
}

plt.rcParams.update({
    "font.family": "Neue Haas Grotesk Text Pro",
    "font.size": 8,
    "axes.titlesize": 9,
    "axes.labelsize": 8,
    "legend.fontsize": 7.5,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "axes.linewidth": 0.4,
    "grid.linewidth": 0.4,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


# =========================================================
# 2. Utility functions
# =========================================================
def safe_pearsonr(x, y, label):
    """Compute Pearson correlation safely."""
    valid = pd.DataFrame({"x": x, "y": y}).dropna()

    if len(valid) < 5:
        log_warning(f"Insufficient data for correlation: {label} | n={len(valid)}")
        return np.nan

    if valid["x"].nunique() < 2 or valid["y"].nunique() < 2:
        log_warning(f"Constant input detected for correlation: {label}")
        return np.nan

    try:
        r, _ = stats.pearsonr(valid["x"], valid["y"])
        return r
    except Exception as exc:
        log_warning(f"Pearson correlation failed: {label} | {exc}")
        return np.nan


def load_data():
    """Load and clean ROI-level source data."""
    if not os.path.exists(INPUT_CSV):
        log_warning(f"Missing input CSV: {INPUT_CSV}")
        raise FileNotFoundError(INPUT_CSV)

    df = pd.read_csv(INPUT_CSV)

    required_cols = [
        "Subj",
        "Condition",
        "Hemi",
        "ROI_Name",
        "Thickness",
        "Myelin_BC",
    ]

    missing_cols = [
        col for col in required_cols
        if col not in df.columns
    ]

    if missing_cols:
        log_warning(f"Missing required columns: {missing_cols}")
        raise ValueError(f"Missing required columns: {missing_cols}")

    df["Thickness"] = pd.to_numeric(df["Thickness"], errors="coerce")
    df["Myelin_BC"] = pd.to_numeric(df["Myelin_BC"], errors="coerce")
    df["Hemi_ROI"] = df["Hemi"].astype(str) + "_" + df["ROI_Name"].astype(str)

    df = df[df["Condition"].isin(ORDER_METHODS)].copy()

    empty_mask = (df["Thickness"] == 0) & (df["Myelin_BC"] == 0)
    n_empty = int(empty_mask.sum())

    if n_empty > 0:
        empty_rois = sorted(df.loc[empty_mask, "Hemi_ROI"].unique())
        log_warning(f"Empty ROI rows removed: n={n_empty} | ROIs={empty_rois}")
        df = df.loc[~empty_mask].copy()

    log_info(f"Loaded rows after cleaning: {len(df)}")

    for method in ORDER_METHODS:
        n_rows = len(df[df["Condition"] == method])
        log_info(f"Rows for {method}: {n_rows}")

    return df


# =========================================================
# 3. Main figure generation
# =========================================================
def main():
    """Generate Figure 3."""
    log_info("Started Figure 3 generation")

    df = load_data()

    fig, (ax1, ax2) = plt.subplots(
        1,
        2,
        figsize=(figure_width, figure_height),
    )

    ax1.set_box_aspect(1)
    ax2.set_box_aspect(1)

    # -----------------------------------------------------
    # Panel A: pooled subject-ROI scatter
    # -----------------------------------------------------
    for method in DRAW_ORDER:
        data = df[df["Condition"] == method].dropna(
            subset=["Thickness", "Myelin_BC"]
        )

        if len(data) < 5:
            log_warning(f"Too few rows for Panel A: {method} | n={len(data)}")
            continue

        r_val = safe_pearsonr(
            data["Myelin_BC"],
            data["Thickness"],
            f"Panel A pooled association | {method}",
        )

        if np.isfinite(r_val):
            log_info(
                f"Panel A correlation: {method} | "
                f"r={r_val:.4f} | n={len(data)}"
            )

        sns.regplot(
            x="Myelin_BC",
            y="Thickness",
            data=data,
            ax=ax1,
            label=LABELS[method],
            color=COLORS.get(method, "#95a5a6"),
            scatter_kws={
                "alpha": 0.08,
                "s": 7,
                "linewidths": 0,
            },
            line_kws={
                "lw": 0.8,
            },
            ci=None,
        )

    ax1.set_title("Global Thickness–Myelin Association", pad=10)
    ax1.set_xlabel("T1w/T2w-derived Myelin", labelpad=4)
    ax1.set_ylabel("Cortical Thickness (mm)", labelpad=1)
    ax1.grid(True, linestyle=":", alpha=0.5)

    handles, labels = ax1.get_legend_handles_labels()
    handle_dict = dict(zip(labels, handles))

    ordered_handles = []
    ordered_labels = []

    for method in ORDER_METHODS:
        label = LABELS[method]

        if label in handle_dict:
            ordered_handles.append(handle_dict[label])
            ordered_labels.append(label)
        else:
            log_warning(f"Legend handle missing: {method}")

    legend = ax1.legend(
        ordered_handles,
        ordered_labels,
        loc="upper right",
        frameon=False,
        handlelength=1.2,
        borderpad=0.2,
        labelspacing=0.3,
    )

    for legend_handle in legend.legend_handles:
        legend_handle.set_alpha(1.0)

    # -----------------------------------------------------
    # Panel B: ROI-wise correlation distribution
    # -----------------------------------------------------
    roi_corrs = []

    for hemi_roi in sorted(df["Hemi_ROI"].unique()):
        for method in ORDER_METHODS:
            sub = df[
                (df["Hemi_ROI"] == hemi_roi)
                & (df["Condition"] == method)
            ].dropna(subset=["Thickness", "Myelin_BC"])

            if len(sub) < 5:
                log_warning(
                    f"Too few subject-level values for ROI correlation: "
                    f"{hemi_roi} | {method} | n={len(sub)}"
                )
                continue

            r = safe_pearsonr(
                sub["Thickness"],
                sub["Myelin_BC"],
                f"ROI-wise association | {hemi_roi} | {method}",
            )

            if np.isfinite(r):
                roi_corrs.append({
                    "Method": LABELS[method],
                    "r": r,
                    "Hemi_ROI": hemi_roi,
                })

    df_dist = pd.DataFrame(roi_corrs)

    if df_dist.empty:
        log_warning("No valid ROI-wise correlations were computed.")
        raise ValueError("No valid ROI-wise correlations were computed.")

    for method in ORDER_LABELS:
        n_roi = len(df_dist[df_dist["Method"] == method])
        log_info(f"Valid ROI correlations for {method}: n={n_roi}")

    means = df_dist.groupby("Method")["r"].mean().reindex(ORDER_LABELS)

    sns.violinplot(
        x="Method",
        y="r",
        hue="Method",
        data=df_dist,
        ax=ax2,
        order=ORDER_LABELS,
        palette=palette_labeled,
        inner="quartile",
        linewidth=0.5,
        legend=False,
        cut=1.5,
    )

    for i, method in enumerate(ORDER_LABELS):
        mean_val = means.loc[method]

        if pd.isna(mean_val):
            log_warning(f"Mean ROI-wise correlation is NaN: {method}")
            continue

        ax2.hlines(
            mean_val,
            i - 0.2,
            i + 0.2,
            colors="black",
            lw=1.2,
            zorder=5,
        )

        log_info(f"Mean ROI-wise correlation: {method} | r={mean_val:.4f}")

    for line in ax2.get_lines():
        if line.get_linestyle() in ["--", ":", "-."]:
            line.set_linewidth(0.8)
            line.set_alpha(0.6)

    ax2.axhline(
        0,
        color="black",
        linestyle="--",
        lw=0.6,
        alpha=0.5,
    )

    ax2.set_title("Distribution of ROI-wise Correlations", pad=10)
    ax2.set_ylabel("Pearson Correlation Coefficient", labelpad=1)
    ax2.set_xlabel("")
    ax2.set_ylim(-1.1, 1.1)

    for ax in [ax1, ax2]:
        ax.tick_params(length=3, width=0.4)

    # -----------------------------------------------------
    # Layout
    # -----------------------------------------------------
    plt.subplots_adjust(
        left=0.08,
        right=0.98,
        bottom=0.16,
        top=0.86,
        wspace=0.28,
    )

    # Panel labels
    ax1.text(
        -0.12,
        1.12,
        "A",
        transform=ax1.transAxes,
        fontsize=10,
        fontweight="bold",
        va="top",
        ha="left",
        clip_on=False,
    )

    ax2.text(
        -0.12,
        1.12,
        "B",
        transform=ax2.transAxes,
        fontsize=10,
        fontweight="bold",
        va="top",
        ha="left",
        clip_on=False,
    )

    plt.savefig(
        OUTPUT_PATH,
        dpi=DPI,
        bbox_inches="tight",
    )

    plt.close()

    log_info(f"Saved Figure 3: {OUTPUT_PATH}")
    log_info("Finished Figure 3 generation")

    print(f"\n[Completed] Figure 3 generated successfully: {OUTPUT_PATH}")
    print(f"Run log: {RUN_LOG}")
    print(f"Error log: {ERROR_LOG}")


if __name__ == "__main__":
    main()
