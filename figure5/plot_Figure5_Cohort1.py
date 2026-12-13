#!/usr/bin/env python3
# Plot cortical thickness agreement in Cohort 1 using thickness_s4.
# Report pooled and individual statistics for thickness_s4 and MyelinMap_BC_s4.

import logging
import csv
import json
from datetime import datetime, timezone
from figure5_cifti import load_cifti
from pathlib import Path

import numpy as np
import nibabel as nib
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from scipy.stats import pearsonr


# =========================================================
# 0. Logging
# =========================================================
def setup_logger(output_dir):
    """Set up run and error loggers."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    run_log = output_dir / "figure5_run.log"
    error_log = output_dir / "figure5_error.log"

    logger = logging.getLogger("figure5_logger")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()

    run_handler = logging.FileHandler(run_log, mode="w")
    run_handler.setLevel(logging.INFO)
    run_handler.setFormatter(logging.Formatter("[%(asctime)s] %(message)s"))

    error_handler = logging.FileHandler(error_log, mode="w")
    error_handler.setLevel(logging.WARNING)
    error_handler.setFormatter(
        logging.Formatter("[%(asctime)s] [%(levelname)s] %(message)s")
    )

    logger.addHandler(run_handler)
    logger.addHandler(error_handler)

    return logger, run_log, error_log


# =========================================================
# 1. Functions
# =========================================================
def safe_pearsonr(x, y, label, logger):
    """Compute Pearson correlation safely."""
    valid = np.isfinite(x) & np.isfinite(y)

    x_valid = x[valid]
    y_valid = y[valid]

    if len(x_valid) < 3:
        logger.warning(
            f"Insufficient data for Pearson correlation: " f"{label} | n={len(x_valid)}"
        )
        raise ValueError(f"Undefined correlation: {label}")

    if np.unique(x_valid).size < 2 or np.unique(y_valid).size < 2:
        logger.warning(f"Constant input detected for Pearson correlation: {label}")
        raise ValueError(f"Undefined correlation: {label}")

    try:
        r, _ = pearsonr(x_valid, y_valid)
        return r
    except Exception as exc:
        logger.warning(f"Pearson correlation failed: {label} | {exc}")
        raise ValueError(f"Undefined correlation: {label}")


# =========================================================
# 2. Configuration
# =========================================================
COHORT1_ROOT = Path("/mnt/data/Cohort1")

CONDITION_ROOTS = {
    "FastSurfer": COHORT1_ROOT / "FastSurfer",
    "LogStrip": COHORT1_ROOT / "LogStrip",
    "LogHybrid": COHORT1_ROOT / "LogHybrid",
    "FS6": COHORT1_ROOT / "FS6",
}

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from subject_ids import load_subjects

SUBJECTS = load_subjects("C1")

TARGET_MEASURE = "thickness_s4"

REFERENCE = "FastSurfer"

COMPARE_CONDITIONS = [
    "LogStrip",
    "LogHybrid",
    "FS6",
]

CMAPS = {
    "LogStrip": "Greens",
    "LogHybrid": "Blues",
    "FS6": "Purples",
}

OUTPUT_DIR = Path(__file__).resolve().parent / "results" / "C1"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

logger, run_log, error_log = setup_logger(OUTPUT_DIR)
logger.info("Started Figure 5 generation")


# =========================================================
# 3. Figure settings
# =========================================================
MM = 1.0 / 25.4

FIGURE_WIDTH_MM = 190.0
FIGURE_HEIGHT_MM = 110.0
DPI = 600

plt.rcParams.update(
    {
        "font.family": "TeX Gyre Heros",
        "font.size": 8,
        "axes.titlesize": 8,
        "axes.labelsize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "axes.linewidth": 0.4,
        "grid.linewidth": 0.4,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)


# =========================================================
# 4. CIFTI path
# =========================================================
def get_cifti_path(condition, subject):
    """Return thickness CIFTI path."""
    return (
        CONDITION_ROOTS[condition]
        / subject
        / "MNINonLinear"
        / "fsaverage_LR32k"
        / f"{subject}.{TARGET_MEASURE}.32k_fs_LR.dscalar.nii"
    )


# =========================================================
# 5. Data aggregation
#
# Correlation:
#   X = comparison condition
#   Y = FastSurfer
#
# Bland-Altman:
#   Mean       = (FastSurfer + comparison) / 2
#   Difference = FastSurfer - comparison
# =========================================================
# Check all expected inputs before pooling vertices.
required_inputs = [
    CONDITION_ROOTS[c]
    / subject
    / "MNINonLinear"
    / "fsaverage_LR32k"
    / f"{subject}.{measure}.32k_fs_LR.dscalar.nii"
    for subject in SUBJECTS
    for c in CONDITION_ROOTS
    for measure in ("thickness_s4", "MyelinMap_BC_s4")
]
metadata_path = OUTPUT_DIR / "run_metadata.json"
metadata = {
    "status": "running",
    "started_utc": datetime.now(timezone.utc).isoformat(),
    "subjects": SUBJECTS,
    "conditions": list(CONDITION_ROOTS),
    "smoothing": "precomputed matched 4 mm FWHM _s4 inputs",
    "vertex_matching": "cortical hemisphere and vertex ID in fsLR32k",
    "validity": "pairwise common finite positive cortical vertices",
    "aggregation": "pooled subject vertices; separate within-subject Pearson r",
        "subject_r_summary": "arithmetic mean",
    "difference": "first minus second; plots FastSurfer minus comparison",
    "LoA": "descriptive pooled vertex differences, mean +/- 1.96 * SD (ddof=0)",
    "inputs": [str(p) for p in required_inputs],
}
metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
missing = [str(p) for p in required_inputs if not p.is_file()]
if missing:
    metadata["status"] = "failed"
    metadata["missing_inputs"] = missing
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    raise FileNotFoundError("Required inputs missing:\n" + "\n".join(missing))

merged_data = {
    condition: {
        "x": [],
        "y": [],
        "mean": [],
        "diff": [],
        "subject_r": [],
        "n_vertices": [],
    }
    for condition in COMPARE_CONDITIONS
}


for subject in SUBJECTS:

    logger.info(f"Processing subject: {subject}")

    fastsurfer_path = get_cifti_path(
        REFERENCE,
        subject,
    )

    fastsurfer_data = load_cifti(
        fastsurfer_path,
        logger,
    )

    if fastsurfer_data is None:
        logger.warning(
            f"Skipping subject because FastSurfer file is "
            f"missing or invalid: {subject}"
        )
        continue

    for condition in COMPARE_CONDITIONS:

        comparison_path = get_cifti_path(
            condition,
            subject,
        )

        comparison_data = load_cifti(
            comparison_path,
            logger,
        )

        if comparison_data is None:
            logger.warning(
                f"Skipping comparison because file is "
                f"missing or invalid: {subject} | {condition}"
            )
            continue

        if fastsurfer_data.shape != comparison_data.shape:
            logger.warning(
                f"Shape mismatch: {subject} | {condition} | "
                f"FastSurfer={fastsurfer_data.shape}, "
                f"{condition}={comparison_data.shape}"
            )
            continue

        mask = (
            np.isfinite(fastsurfer_data)
            & np.isfinite(comparison_data)
            & (fastsurfer_data > 0)
            & (comparison_data > 0)
        )

        n_valid = int(mask.sum())
        merged_data[condition]["n_vertices"].append(n_valid)

        if n_valid < 3:
            raise ValueError(
                f"Too few common valid vertices: {subject} | {condition} | n={n_valid}"
            )
            logger.warning(
                f"Too few valid vertices: " f"{subject} | {condition} | n={n_valid}"
            )
            continue

        # X = comparison condition
        x = comparison_data[mask]

        # Y = FastSurfer
        y = fastsurfer_data[mask]

        subject_r = safe_pearsonr(
            x,
            y,
            f"{subject} | FastSurfer vs {condition}",
            logger,
        )

        merged_data[condition]["subject_r"].append(subject_r)
        merged_data[condition]["x"].extend(x.tolist())
        merged_data[condition]["y"].extend(y.tolist())

        merged_data[condition]["mean"].extend(((y + x) / 2.0).tolist())

        # Difference = FastSurfer - comparison condition
        merged_data[condition]["diff"].extend((y - x).tolist())

        if np.isfinite(subject_r):
            logger.info(
                f"Added data: {subject} | "
                f"FastSurfer vs {condition} | "
                f"n_vertices={n_valid} | "
                f"subject_r={subject_r:.4f}"
            )


# =========================================================
# 6. Plotting
# =========================================================
fig, axes = plt.subplots(
    2,
    3,
    figsize=(
        FIGURE_WIDTH_MM * MM,
        FIGURE_HEIGHT_MM * MM,
    ),
)

plt.subplots_adjust(
    left=0.07,
    right=0.93,
    bottom=0.08,
    top=0.94,
    wspace=0.35,
    hspace=0.35,
)


for i, condition in enumerate(COMPARE_CONDITIONS):

    x = np.asarray(
        merged_data[condition]["x"],
        dtype=float,
    )

    y = np.asarray(
        merged_data[condition]["y"],
        dtype=float,
    )

    mean_values = np.asarray(
        merged_data[condition]["mean"],
        dtype=float,
    )

    diff_values = np.asarray(
        merged_data[condition]["diff"],
        dtype=float,
    )

    if len(x) < 3 or len(y) < 3:
        logger.warning(
            f"Skipping plot because merged data are " f"insufficient: {condition}"
        )
        continue

    pooled_r = safe_pearsonr(
        x,
        y,
        f"pooled FastSurfer vs {condition}",
        logger,
    )

    subject_r_values = np.asarray(
        merged_data[condition]["subject_r"],
        dtype=float,
    )

    subject_r_mean = (
        np.nanmean(subject_r_values) if len(subject_r_values) > 0 else np.nan
    )

    bias = np.nanmean(diff_values)
    sd_diff = np.nanstd(diff_values)

    upper_loa = bias + 1.96 * sd_diff
    lower_loa = bias - 1.96 * sd_diff

    logger.info(
        f"Pooled result: FastSurfer vs {condition} | "
        f"pooled_r={pooled_r:.4f} | "
        f"mean_subject_r={subject_r_mean:.4f} | "
        f"bias={bias:.4f} mm | "
        f"lower_LoA={lower_loa:.4f} mm | "
        f"upper_LoA={upper_loa:.4f} mm | "
        f"n_vertices={len(x)}"
    )

    # -----------------------------------------------------
    # A. Correlation
    # -----------------------------------------------------
    ax_a = axes[0, i]
    ax_a.set_box_aspect(1)

    hb_a = ax_a.hexbin(
        x,
        y,
        gridsize=120,
        cmap=CMAPS[condition],
        mincnt=1,
        bins="log",
        edgecolors="none",
        alpha=0.9,
    )

    ax_a.plot(
        [0.5, 5.0],
        [0.5, 5.0],
        "r--",
        lw=0.5,
        alpha=0.2,
    )

    ax_a.set_xlim(0.5, 5.0)
    ax_a.set_ylim(0.5, 5.0)

    ax_a.set_title(
        f"$r$ = {pooled_r:.3f}",
        pad=6,
    )

    ax_a.set_xlabel(
        f"{condition} Thickness (mm)",
        labelpad=2.5,
    )

    if i == 0:
        ax_a.set_ylabel(
            "FastSurfer Thickness (mm)",
            labelpad=1,
        )

    ax_a.xaxis.set_major_locator(ticker.MultipleLocator(1))
    ax_a.xaxis.set_minor_locator(ticker.MultipleLocator(0.5))
    ax_a.yaxis.set_major_locator(ticker.MultipleLocator(1))
    ax_a.yaxis.set_minor_locator(ticker.MultipleLocator(0.5))

    ax_a.tick_params(
        which="major",
        length=3,
        width=0.4,
    )

    ax_a.tick_params(
        which="minor",
        length=2,
        width=0.3,
    )

    cb_a = fig.colorbar(
        hb_a,
        ax=ax_a,
        fraction=0.046,
        pad=0.04,
    )

    cb_a.outline.set_linewidth(0.3)

    cb_a.ax.tick_params(
        labelsize=6,
        length=3,
        width=0.3,
    )

    # -----------------------------------------------------
    # B. Bland-Altman
    # -----------------------------------------------------
    ax_b = axes[1, i]
    ax_b.set_box_aspect(1)

    hb_b = ax_b.hexbin(
        mean_values,
        diff_values,
        gridsize=120,
        cmap=CMAPS[condition],
        mincnt=1,
        bins="log",
        edgecolors="none",
        alpha=0.9,
    )

    ax_b.axhline(
        bias,
        color="red",
        linestyle="-",
        lw=0.7,
    )

    ax_b.axhline(
        upper_loa,
        color="red",
        linestyle="--",
        lw=0.5,
        alpha=0.4,
    )

    ax_b.axhline(
        lower_loa,
        color="red",
        linestyle="--",
        lw=0.5,
        alpha=0.4,
    )

    ax_b.set_xlim(0.5, 5.0)
    ax_b.set_ylim(-1.2, 1.2)

    ax_b.set_title(
        f"Bias = {bias:.3f} mm",
        pad=6,
    )

    ax_b.set_xlabel(
        "Mean Thickness (mm)",
        labelpad=2.5,
    )

    if i == 0:
        ax_b.set_ylabel(
            "Difference (mm)",
            labelpad=1,
        )

    ax_b.xaxis.set_major_locator(ticker.MultipleLocator(1))
    ax_b.xaxis.set_minor_locator(ticker.MultipleLocator(0.5))
    ax_b.yaxis.set_major_locator(ticker.MultipleLocator(0.5))
    ax_b.yaxis.set_minor_locator(ticker.MultipleLocator(0.25))

    ax_b.tick_params(
        which="major",
        length=3,
        width=0.4,
    )

    ax_b.tick_params(
        which="minor",
        length=2,
        width=0.3,
    )

    cb_b = fig.colorbar(
        hb_b,
        ax=ax_b,
        fraction=0.046,
        pad=0.04,
    )

    cb_b.outline.set_linewidth(0.3)

    cb_b.ax.tick_params(
        labelsize=6,
        length=3,
        width=0.3,
    )


# =========================================================
# 7. Panel labels
# =========================================================
fig.text(
    0.01,
    0.98,
    "A",
    fontsize=10,
    fontweight="bold",
    va="top",
)

fig.text(
    0.01,
    0.49,
    "B",
    fontsize=10,
    fontweight="bold",
    va="top",
)


# =========================================================
# 8. Save
# =========================================================
output_png = OUTPUT_DIR / "Figure5_C1_thickness_agreement.png"

plt.savefig(
    output_png,
    dpi=DPI,
)

plt.close(fig)

logger.info(f"Figure saved: {output_png}")

# =========================================================
# 9. Pairwise statistics
# =========================================================
TEXT_MEASURES = ["thickness_s4", "MyelinMap_BC_s4"]
TEXT_PAIRS = [
    ("FastSurfer", "LogStrip"),
    ("FastSurfer", "LogHybrid"),
    ("FastSurfer", "FS6"),
    ("LogStrip", "LogHybrid"),
    ("FS6", "LogStrip"),
    ("FS6", "LogHybrid"),
]
OUTPUT_STATS = OUTPUT_DIR / "Figure5_C1_additional_vertex_statistics.txt"


def text_cifti_path(condition, subject, measure):
    return (
        CONDITION_ROOTS[condition]
        / subject
        / "MNINonLinear"
        / "fsaverage_LR32k"
        / f"{subject}.{measure}.32k_fs_LR.dscalar.nii"
    )


subject_rows = []
with open(OUTPUT_STATS, "w", encoding="utf-8") as f:
    f.write("Cohort 1: vertex-wise agreement (s4)\n")
    f.write("Pooled correlations concatenate all valid subject vertices.\n")
    f.write("Subject-wise correlations are computed within each subject.\n")
    f.write("Difference = first condition - second condition.\n")
    f.write("SD for pooled differences uses ddof=0; subject r SD uses ddof=1.\n\n")

    for measure in TEXT_MEASURES:
        unit = " mm" if measure == "thickness_s4" else ""
        f.write(f"\n{'=' * 65}\nMeasure: {measure}\n{'=' * 65}\n")

        for first, second in TEXT_PAIRS:
            pooled_first = []
            pooled_second = []
            individual = []

            for subject in SUBJECTS:
                first_data = load_cifti(
                    text_cifti_path(first, subject, measure), logger
                )
                second_data = load_cifti(
                    text_cifti_path(second, subject, measure), logger
                )

                if first_data is None or second_data is None:
                    logger.warning(
                        f"Text stats skipped: {measure} | {subject} | {first} vs {second}"
                    )
                    continue
                if first_data.shape != second_data.shape:
                    logger.warning(
                        f"Text stats shape mismatch: {measure} | {subject} | {first} vs {second}"
                    )
                    continue

                valid = (
                    np.isfinite(first_data)
                    & np.isfinite(second_data)
                    & (first_data > 0)
                    & (second_data > 0)
                )
                a = first_data[valid]
                b = second_data[valid]
                if len(a) < 3:
                    raise ValueError(
                        f"Too few common valid vertices: {subject} | {first} vs {second}"
                    )
                    logger.warning(
                        f"Text stats insufficient vertices: {measure} | {subject} | {first} vs {second}"
                    )
                    continue

                r = safe_pearsonr(
                    a, b, f"{measure} | {subject} | {first} vs {second}", logger
                )
                d = a - b
                bias = float(np.mean(d))
                sd = float(np.std(d))
                individual.append(
                    (subject, len(a), r, bias, bias - 1.96 * sd, bias + 1.96 * sd)
                )
                subject_rows.append(
                    {
                        "Measure": measure,
                        "Subject": subject,
                        "First": first,
                        "Second": second,
                        "Valid_vertices": len(a),
                        "Pearson_r": r,
                        "Bias": bias,
                        "SD_difference": sd,
                        "Lower_LoA": bias - 1.96 * sd,
                        "Upper_LoA": bias + 1.96 * sd,
                    }
                )
                pooled_first.append(a)
                pooled_second.append(b)

            f.write(f"\n{first} vs {second}\n{'-' * 50}\n")
            if not pooled_first:
                f.write("No valid subjects.\n")
                continue

            a = np.concatenate(pooled_first)
            b = np.concatenate(pooled_second)
            d = a - b
            pooled_r = safe_pearsonr(
                a, b, f"pooled {measure} | {first} vs {second}", logger
            )
            bias = float(np.mean(d))
            sd = float(np.std(d))
            rs = np.asarray([entry[2] for entry in individual], dtype=float)
            finite_rs = rs[np.isfinite(rs)]
            mean_r = float(np.mean(finite_rs)) if len(finite_rs) else np.nan
            sd_r = float(np.std(finite_rs, ddof=1)) if len(finite_rs) > 1 else np.nan

            f.write(f"Subjects: {len(individual)}/{len(SUBJECTS)}\n")
            f.write(f"Pooled valid vertices: {len(a)}\n")
            f.write(f"Pooled Pearson r: {pooled_r:.6f}\n")
            f.write(f"Subject-wise mean r: {mean_r:.6f}\n")
            f.write(f"Subject-wise SD r: {sd_r:.6f}\n")
            f.write(f"Bias ({first} - {second}): {bias:.6f}{unit}\n")
            f.write(f"SD of differences: {sd:.6f}{unit}\n")
            f.write(
                f"95% LoA: {bias - 1.96 * sd:.6f} to {bias + 1.96 * sd:.6f}{unit}\n"
            )
            f.write("Subject-level results:\n")
            for subject, n, r, subj_bias, lower, upper in individual:
                f.write(
                    f"  {subject}: n={n}, r={r:.6f}, "
                    f"bias={subj_bias:.6f}{unit}, "
                    f"LoA={lower:.6f} to {upper:.6f}{unit}\n"
                )

logger.info(f"Additional statistics saved: {OUTPUT_STATS}")
print(f"Additional statistics: {OUTPUT_STATS}")

logger.info("Finished Figure 5 generation")

print(f"[Completed] Figure saved to: {output_png}")
print(f"Run log: {run_log}")
print(f"Error log: {error_log}")

with (OUTPUT_DIR / "Figure5_subjectwise_statistics.csv").open(
    "w", newline="", encoding="utf-8-sig"
) as f:
    writer = csv.DictWriter(f, fieldnames=list(subject_rows[0]))
    writer.writeheader()
    writer.writerows(subject_rows)
metadata["status"] = "complete"
metadata["finished_utc"] = datetime.now(timezone.utc).isoformat()
metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
