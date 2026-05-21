import os
import logging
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
def setup_logger():
    """Set up run and error loggers in the current directory."""
    run_log = "figure2_run.log"
    error_log = "figure2_error.log"

    logger = logging.getLogger("figure2_logger")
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
def load_cifti(path, logger):
    """Load a CIFTI file and return a one-dimensional data array."""
    if not os.path.exists(path):
        logger.warning(f"Missing CIFTI file: {path}")
        return None

    try:
        img = nib.load(path)
        data = img.get_fdata().squeeze()
        return np.asarray(data)
    except Exception as exc:
        logger.warning(f"Failed to load CIFTI file: {path} | {exc}")
        return None


def safe_pearsonr(x, y, label, logger):
    """Compute Pearson correlation safely."""
    valid = np.isfinite(x) & np.isfinite(y)

    x_valid = x[valid]
    y_valid = y[valid]

    if len(x_valid) < 3:
        logger.warning(
            f"Insufficient data for Pearson correlation: {label} | n={len(x_valid)}"
        )
        return np.nan

    if np.unique(x_valid).size < 2 or np.unique(y_valid).size < 2:
        logger.warning(f"Constant input detected for Pearson correlation: {label}")
        return np.nan

    try:
        r, _ = pearsonr(x_valid, y_valid)
        return r
    except Exception as exc:
        logger.warning(f"Pearson correlation failed: {label} | {exc}")
        return np.nan


# =========================================================
# 2. Configuration
# =========================================================
logger, run_log, error_log = setup_logger()
logger.info("Started Figure 2 generation")

target_measure = "thickness_s4"
proposed = "t2log-hybrid"
proposed_label = "LogHybrid"

ref_conditions = ["FastSurfer", "FS7", "FS6"]
ref_labels = {
    "FastSurfer": "FastSurfer",
    "FS7": "FS7",
    "FS6": "FS6",
}

subj_list = ["sub-001", "sub-002", "sub-003", "sub-004", "sub-005", "sub-006", "sub-007", "sub-008", "sub-009", "sub-010"]

base_dir = "/path/to/processed_data"
output_dir = "./"
os.makedirs(output_dir, exist_ok=True)

cmaps = ["Greens", "Blues", "Purples"]

# Figure size: two-column width, 174 mm
mm_to_inch = 1 / 25.4
width_2column = 174 * mm_to_inch
height = 110 * mm_to_inch

# Publication-quality font and line settings
plt.rcParams.update({
    "font.family": "Neue Haas Grotesk Text Pro",
    "font.size": 8,
    "axes.titlesize": 8,
    "axes.labelsize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "axes.linewidth": 0.4,
    "grid.linewidth": 0.4,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


# =========================================================
# 3. Data aggregation
# =========================================================
merged_data = {
    ref: {
        "x": [],
        "y": [],
        "mean": [],
        "diff": [],
        "subject_r": [],
        "n_vertices": [],
    }
    for ref in ref_conditions
}

for subj in subj_list:
    logger.info(f"Processing subject: {subj}")

    f_prop = (
        f"{base_dir}/{proposed}/{subj}/MNINonLinear/fsaverage_LR32k/"
        f"{subj}.{target_measure}.32k_fs_LR.dscalar.nii"
    )

    data_p = load_cifti(f_prop, logger)

    if data_p is None:
        logger.warning(f"Skipping subject because proposed file is missing or invalid: {subj}")
        continue

    for ref in ref_conditions:
        f_ref = (
            f"{base_dir}/{ref}/{subj}/MNINonLinear/fsaverage_LR32k/"
            f"{subj}.{target_measure}.32k_fs_LR.dscalar.nii"
        )

        data_r = load_cifti(f_ref, logger)

        if data_r is None:
            logger.warning(
                f"Skipping comparison because reference file is missing or invalid: {subj} | {ref}"
            )
            continue

        if data_p.shape != data_r.shape:
            logger.warning(
                f"Shape mismatch: {subj} | {ref} | "
                f"proposed={data_p.shape}, reference={data_r.shape}"
            )
            continue

        mask = (
            np.isfinite(data_p)
            & np.isfinite(data_r)
            & (data_p > 0)
            & (data_r > 0)
        )

        n_valid = int(mask.sum())
        merged_data[ref]["n_vertices"].append(n_valid)

        if n_valid < 3:
            logger.warning(f"Too few valid vertices: {subj} | {ref} | n={n_valid}")
            continue

        p = data_p[mask]
        r = data_r[mask]

        subj_r = safe_pearsonr(
            r,
            p,
            f"{subj} | {proposed_label} vs {ref_labels[ref]}",
            logger,
        )

        merged_data[ref]["subject_r"].append(subj_r)
        merged_data[ref]["x"].extend(r.tolist())
        merged_data[ref]["y"].extend(p.tolist())
        merged_data[ref]["mean"].extend(((p + r) / 2.0).tolist())
        merged_data[ref]["diff"].extend((p - r).tolist())

        if np.isfinite(subj_r):
            logger.info(
                f"Added data: {subj} | {proposed_label} vs {ref_labels[ref]} | "
                f"n_vertices={n_valid} | subject_r={subj_r:.4f}"
            )
        else:
            logger.info(
                f"Added data: {subj} | {proposed_label} vs {ref_labels[ref]} | "
                f"n_vertices={n_valid} | subject_r=NaN"
            )


# =========================================================
# 4. Plotting
# =========================================================
fig, axes = plt.subplots(2, 3, figsize=(width_2column, height))

plt.subplots_adjust(
    left=0.07,
    right=0.93,
    bottom=0.08,
    top=0.94,
    wspace=0.35,
    hspace=0.35,
)

for i, ref in enumerate(ref_conditions):
    label = ref_labels[ref]

    x = np.array(merged_data[ref]["x"])
    y = np.array(merged_data[ref]["y"])
    m = np.array(merged_data[ref]["mean"])
    d = np.array(merged_data[ref]["diff"])

    if len(x) < 3 or len(y) < 3:
        logger.warning(f"Skipping plot because merged data are insufficient: {label}")
        continue

    r_val = safe_pearsonr(x, y, f"pooled {proposed_label} vs {label}", logger)

    subject_r_values = np.array(merged_data[ref]["subject_r"], dtype=float)
    subject_r_mean = np.nanmean(subject_r_values) if len(subject_r_values) > 0 else np.nan

    if np.isfinite(r_val) and np.isfinite(subject_r_mean):
        logger.info(
            f"Pooled result: {proposed_label} vs {label} | "
            f"pooled_r={r_val:.4f} | mean_subject_r={subject_r_mean:.4f} | "
            f"n_vertices={len(x)}"
        )
    else:
        logger.info(
            f"Pooled result: {proposed_label} vs {label} | "
            f"pooled_r={r_val} | mean_subject_r={subject_r_mean} | n_vertices={len(x)}"
        )

    # -----------------------------------------------------
    # A. Correlation hexbin plot
    # -----------------------------------------------------
    ax_a = axes[0, i]
    ax_a.set_box_aspect(1)

    hb_a = ax_a.hexbin(
        x,
        y,
        gridsize=120,
        cmap=cmaps[i],
        mincnt=1,
        bins="log",
        edgecolors="none",
        alpha=0.9,
    )

    ax_a.plot([0.5, 5.0], [0.5, 5.0], "r--", lw=0.5, alpha=0.2)

    ax_a.set_xlim(0.5, 5.0)
    ax_a.set_ylim(0.5, 5.0)

    ax_a.set_title(f"$r$ = {r_val:.3f}", pad=6)
    ax_a.set_xlabel(f"{label} Thickness (mm)", labelpad=2.5)

    if i == 0:
        ax_a.set_ylabel(f"{proposed_label} Thickness (mm)", labelpad=1)

    ax_a.xaxis.set_major_locator(ticker.MultipleLocator(1))
    ax_a.xaxis.set_minor_locator(ticker.MultipleLocator(0.5))
    ax_a.yaxis.set_major_locator(ticker.MultipleLocator(1))
    ax_a.yaxis.set_minor_locator(ticker.MultipleLocator(0.5))

    ax_a.tick_params(which="major", length=3, width=0.4)
    ax_a.tick_params(which="minor", length=2, width=0.3)

    cb_a = fig.colorbar(hb_a, ax=ax_a, fraction=0.046, pad=0.04)
    cb_a.outline.set_linewidth(0.3)
    cb_a.ax.tick_params(labelsize=6, length=3, width=0.3)

    # -----------------------------------------------------
    # B. Bland-Altman hexbin plot
    # -----------------------------------------------------
    ax_b = axes[1, i]
    ax_b.set_box_aspect(1)

    hb_b = ax_b.hexbin(
        m,
        d,
        gridsize=120,
        cmap=cmaps[i],
        mincnt=1,
        bins="log",
        edgecolors="none",
        alpha=0.9,
    )

    md = np.nanmean(d)
    sd = np.nanstd(d)

    ax_b.axhline(md, color="red", linestyle="-", lw=0.7)
    ax_b.axhline(md + 1.96 * sd, color="red", linestyle="--", lw=0.5, alpha=0.4)
    ax_b.axhline(md - 1.96 * sd, color="red", linestyle="--", lw=0.5, alpha=0.4)

    ax_b.set_xlim(0.5, 5.0)
    ax_b.set_ylim(-1.2, 1.2)

    ax_b.set_title(f"Bias = {md:.3f} mm", pad=6)
    ax_b.set_xlabel("Mean Thickness (mm)", labelpad=2.5)

    if i == 0:
        ax_b.set_ylabel("Difference (mm)", labelpad=1)

    ax_b.xaxis.set_major_locator(ticker.MultipleLocator(1))
    ax_b.xaxis.set_minor_locator(ticker.MultipleLocator(0.5))
    ax_b.yaxis.set_major_locator(ticker.MultipleLocator(0.5))
    ax_b.yaxis.set_minor_locator(ticker.MultipleLocator(0.25))

    ax_b.tick_params(which="major", length=3, width=0.4)
    ax_b.tick_params(which="minor", length=2, width=0.3)

    cb_b = fig.colorbar(hb_b, ax=ax_b, fraction=0.046, pad=0.04)
    cb_b.outline.set_linewidth(0.3)
    cb_b.ax.tick_params(labelsize=6, length=3, width=0.3)


# =========================================================
# 5. Panel labels and saving
# =========================================================
fig.text(0.01, 0.98, "A", fontsize=10, fontweight="bold", va="top")
fig.text(0.01, 0.49, "B", fontsize=10, fontweight="bold", va="top")

output_png = os.path.join(output_dir, "Figure_2.png")

plt.savefig(output_png, dpi=300)
plt.close()

logger.info(f"Figure saved: {output_png}")
logger.info("Finished Figure 2 generation")

print(f"[Completed] Figure saved to: {output_png}")
print(f"Run log: {run_log}")
print(f"Error log: {error_log}")
