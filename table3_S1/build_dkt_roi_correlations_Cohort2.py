#!/usr/bin/env python3
# Calculate across-participant correlations of mean thickness for each DKT region in Cohort 2.
# Write the distribution summary for Table 3 and the regional values for Table S1.

import logging
import os
from pathlib import Path
from itertools import product
import pandas as pd
import numpy as np
from scipy import stats

# ============================================================
# Configuration
# ============================================================

TARGET_METRIC = "Thickness"

SCRIPT_DIR = Path(__file__).resolve().parent
INPUT_CSV = SCRIPT_DIR / "all_subjects_dkt_roi_metrics_Cohort2.csv"
OUTPUT_DIR = SCRIPT_DIR / "results" / "C2"
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from subject_ids import load_subjects

EXPECTED_SUBJECTS = load_subjects("C2")
OUT_SUMMARY = OUTPUT_DIR / "Table3_Main_Summary.csv"
OUT_FULL = OUTPUT_DIR / "TableS1_Full_ROI_List.csv"
OUT_RAW = OUTPUT_DIR / "C2_DKT_ROI_mean_correlations_62ROI.csv"

COMPARISONS = [
    ("LogStrip", "FastSurfer"),
    ("LogHybrid", "FastSurfer"),
    ("LogHybrid", "LogStrip"),
]

# ROI order matches the extraction script.
DKT_ROIS = [
    "caudalanteriorcingulate",
    "caudalmiddlefrontal",
    "cuneus",
    "entorhinal",
    "fusiform",
    "inferiorparietal",
    "inferiortemporal",
    "isthmuscingulate",
    "lateraloccipital",
    "lateralorbitofrontal",
    "lingual",
    "medialorbitofrontal",
    "middletemporal",
    "parahippocampal",
    "paracentral",
    "parsopercularis",
    "parsorbitalis",
    "parstriangularis",
    "pericalcarine",
    "postcentral",
    "posteriorcingulate",
    "precentral",
    "precuneus",
    "rostralanteriorcingulate",
    "rostralmiddlefrontal",
    "superiorfrontal",
    "superiorparietal",
    "superiortemporal",
    "supramarginal",
    "transversetemporal",
    "insula",
]

HEMI_ORDER = [
    "L",
    "R",
]


# ============================================================
# Logging
# ============================================================


def setup_logger():
    """Set up run and error loggers in the cohort output directory."""

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    run_log = OUTPUT_DIR / "dkt_roi_correlations_Cohort2_run.log"
    error_log = OUTPUT_DIR / "dkt_roi_correlations_Cohort2_error.log"

    logger = logging.getLogger("dkt_roi_correlations_cohort2_logger")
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


# ============================================================
# Correlation functions
# ============================================================


def safe_pearsonr(x, y, label, logger):
    """
    Compute Pearson correlation safely.

    Returns
    -------
    r : float
        Pearson correlation coefficient.
    n : int
        Number of valid paired observations.
    """

    valid = pd.DataFrame(
        {
            "x": x,
            "y": y,
        }
    )
    if not np.isfinite(valid.to_numpy(dtype=float)).all() or (valid <= 0).any().any():
        raise ValueError(f"Invalid ROI mean thickness in correlation: {label}")

    n = len(valid)

    if n < 3:

        logger.warning(f"Insufficient paired data for correlation: " f"{label} | n={n}")

        return np.nan, n

    if valid["x"].nunique() < 2 or valid["y"].nunique() < 2:

        logger.warning(f"Constant input detected for correlation: " f"{label} | n={n}")

        return np.nan, n

    try:

        r, _ = stats.pearsonr(valid["x"], valid["y"])

        return r, n

    except Exception as exc:

        logger.warning(f"Pearson correlation failed: " f"{label} | {exc}")

        return np.nan, n


def fisher_mean_r(values):
    """
    Calculate the Fisher-z averaged correlation coefficient.

    Correlation coefficients are clipped slightly inside
    [-1, 1] before arctanh transformation to avoid infinite
    values when r is exactly -1 or 1.
    """

    values = pd.Series(values, dtype=float).dropna()

    if len(values) == 0:
        return np.nan

    r = values.to_numpy()

    r = np.clip(r, -0.999999, 0.999999)

    z = np.arctanh(r)

    mean_z = np.mean(z)

    return np.tanh(mean_z)


# ============================================================
# Formatting functions
# ============================================================


def format_r(value):
    """Format a correlation coefficient."""

    if pd.isna(value):
        return "N/A"

    return f"{value:.3f}"


def format_range(min_value, max_value):
    """Format a correlation range."""

    if pd.isna(min_value) or pd.isna(max_value):
        return "N/A"

    return f"{min_value:.3f} to " f"{max_value:.3f}"


def format_iqr(q1, q3):
    """Format an interquartile range."""

    if pd.isna(q1) or pd.isna(q3):
        return "N/A"

    return f"{q1:.3f} to " f"{q3:.3f}"


def comparison_label(condition_a, condition_b):
    """Return a consistent label for a pipeline comparison."""

    return f"{condition_a} vs {condition_b}"


# ============================================================
# Main analysis
# ============================================================


def build_dkt_roi_correlations():
    """Write across-subject correlations by ROI and their distribution across regions."""

    logger, run_log, error_log = setup_logger()

    logger.info("Started Cohort 2 DKT ROI correlation analysis")

    logger.info(f"Target metric: {TARGET_METRIC}")

    for condition_a, condition_b in COMPARISONS:

        logger.info("Comparison: " f"{condition_a} vs {condition_b}")

    # --------------------------------------------------------
    # Load input data
    # --------------------------------------------------------

    if not os.path.exists(INPUT_CSV):

        logger.warning(f"Missing input file: {INPUT_CSV}")

        raise FileNotFoundError(INPUT_CSV)

    df = pd.read_csv(INPUT_CSV, dtype={"Subj": str})

    required_cols = [
        "Subj",
        "Condition",
        "Hemi",
        "ROI_Name",
        TARGET_METRIC,
    ]

    missing_cols = [col for col in required_cols if col not in df.columns]

    if missing_cols:

        logger.warning(f"Missing required columns: " f"{missing_cols}")

        raise ValueError(f"Missing required columns: " f"{missing_cols}")

    # Require exactly one row for every planned subject/condition/ROI.
    # Never silently average duplicate measurements or omit a subject.
    keys = ["Subj", "Condition", "Hemi", "ROI_Name"]
    conditions = sorted({c for pair in COMPARISONS for c in pair})
    if df[keys].isna().any().any():
        raise ValueError("Missing subject, condition, hemisphere, or ROI identifier")
    if df.duplicated(keys).any():
        raise ValueError("Duplicate subject/condition/hemisphere/ROI rows in input")
    expected = set(product(EXPECTED_SUBJECTS, conditions, HEMI_ORDER, DKT_ROIS))
    actual = set(df[keys].itertuples(index=False, name=None))
    if actual != expected:
        raise ValueError(
            f"Input coverage mismatch: missing={len(expected-actual)}, "
            f"unexpected={len(actual-expected)}; "
            f"missing examples={sorted(expected-actual)[:5]}, "
            f"unexpected examples={sorted(actual-expected)[:5]}"
        )

    df[TARGET_METRIC] = pd.to_numeric(df[TARGET_METRIC], errors="coerce")

    invalid = ~np.isfinite(df[TARGET_METRIC]) | (df[TARGET_METRIC] <= 0)
    if invalid.any():
        details = df.loc[invalid, keys + [TARGET_METRIC]].to_string(index=False)
        message = (
            "Invalid ROI mean thickness (zero, negative, missing, or nonfinite). "
            "Inspect upstream ROI extraction before rerunning.\n" + details
        )
        logger.error(message)
        raise ValueError(message)

    # --------------------------------------------------------
    # --------------------------------------------------------

    analysis_conditions = []

    for condition_a, condition_b in COMPARISONS:

        if condition_a not in analysis_conditions:
            analysis_conditions.append(condition_a)

        if condition_b not in analysis_conditions:
            analysis_conditions.append(condition_b)

    df = df[df["Condition"].isin(analysis_conditions)].copy()

    for cond in analysis_conditions:

        subset_cond = df[df["Condition"] == cond]

        n_rows = len(subset_cond)
        n_subj = subset_cond["Subj"].nunique()

        logger.info(f"Rows for {cond}: " f"{n_rows} | subjects={n_subj}")

        if n_rows == 0:

            logger.warning(f"No rows found for condition: " f"{cond}")

    # --------------------------------------------------------
    # Check duplicates
    # --------------------------------------------------------

    duplicate_mask = df.duplicated(
        subset=[
            "Subj",
            "Condition",
            "Hemi",
            "ROI_Name",
        ],
        keep=False,
    )

    if duplicate_mask.any():

        n_dup = duplicate_mask.sum()

        logger.warning(f"Duplicate rows detected before pivoting: " f"n={n_dup}")

    # --------------------------------------------------------
    # ROI-wise correlations
    # --------------------------------------------------------

    roi_results = []

    for roi_index, roi_name in enumerate(DKT_ROIS):

        for hemi_index, hemi in enumerate(HEMI_ORDER):

            subset_roi = df[(df["ROI_Name"] == roi_name) & (df["Hemi"] == hemi)]

            result = {
                "ROI_Order": roi_index,
                "Hemi_Order": hemi_index,
                "Hemisphere": hemi,
                "ROI_Name": roi_name,
            }

            for condition_a, condition_b in COMPARISONS:

                label = comparison_label(condition_a, condition_b)

                subset_pair = subset_roi[
                    subset_roi["Condition"].isin(
                        [
                            condition_a,
                            condition_b,
                        ]
                    )
                ]

                df_pivot = subset_pair.pivot_table(
                    index="Subj",
                    columns="Condition",
                    values=TARGET_METRIC,
                    aggfunc="mean",
                )

                if (
                    condition_a not in df_pivot.columns
                    or condition_b not in df_pivot.columns
                ):

                    logger.warning(
                        f"Missing condition in ROI correlation: "
                        f"ROI={roi_name}, "
                        f"Hemi={hemi}, "
                        f"comparison={label}"
                    )

                    result[label] = np.nan
                    result[f"N_{label}"] = 0

                    continue

                r, n = safe_pearsonr(
                    df_pivot[condition_a],
                    df_pivot[condition_b],
                    (f"ROI={roi_name}, " f"Hemi={hemi}, " f"{label}"),
                    logger,
                )

                result[label] = r
                result[f"N_{label}"] = n

                if pd.notna(r):

                    logger.info(
                        f"ROI correlation: "
                        f"{hemi}_{roi_name} | "
                        f"{label} | "
                        f"r={r:.6f} | n={n}"
                    )

                else:

                    logger.info(
                        f"ROI correlation: "
                        f"{hemi}_{roi_name} | "
                        f"{label} | "
                        f"r=NaN | n={n}"
                    )

            roi_results.append(result)

    df_roi_res = pd.DataFrame(roi_results)

    logger.info(f"Expected ROI count: " f"{len(DKT_ROIS) * len(HEMI_ORDER)}")

    logger.info(f"Generated ROI result rows: " f"{len(df_roi_res)}")

    # --------------------------------------------------------
    # Summary distribution of ROI-wise correlations
    # --------------------------------------------------------

    summary_rows = []

    for condition_a, condition_b in COMPARISONS:

        label = comparison_label(condition_a, condition_b)

        if label not in df_roi_res.columns:

            logger.warning(f"Missing comparison column in ROI results: " f"{label}")

            continue

        values = pd.to_numeric(df_roi_res[label], errors="coerce").dropna()

        if len(values) == 0:

            logger.warning(f"No valid ROI correlations for summary: " f"{label}")

            summary_rows.append(
                {
                    "Comparison": label,
                    "Fisher-z Mean r": "N/A",
                    "Median r": "N/A",
                    "IQR": "N/A",
                    "Range": "N/A",
                    "Valid ROIs": 0,
                }
            )

            continue

        fisher_r = fisher_mean_r(values)

        median_r = values.median()

        q1 = values.quantile(0.25)
        q3 = values.quantile(0.75)

        min_r = values.min()
        max_r = values.max()

        summary_rows.append(
            {
                "Comparison": label,
                "Fisher-z Mean r": format_r(fisher_r),
                "Median r": format_r(median_r),
                "IQR": format_iqr(q1, q3),
                "Range": format_range(min_r, max_r),
                "Valid ROIs": len(values),
            }
        )

        logger.info(
            f"Summary: "
            f"{label} | "
            f"Fisher-z mean r={fisher_r:.6f} | "
            f"median={median_r:.6f} | "
            f"Q1={q1:.6f} | "
            f"Q3={q3:.6f} | "
            f"min={min_r:.6f} | "
            f"max={max_r:.6f} | "
            f"valid_ROIs={len(values)}"
        )

    df_summary = pd.DataFrame(
        summary_rows,
        columns=[
            "Comparison",
            "Fisher-z Mean r",
            "Median r",
            "IQR",
            "Range",
            "Valid ROIs",
        ],
    )

    # --------------------------------------------------------
    # Full ROI-wise correlations
    # --------------------------------------------------------

    df_full = df_roi_res.copy()

    df_full = df_full.sort_values(
        by=[
            "ROI_Order",
            "Hemi_Order",
        ]
    ).reset_index(drop=True)

    comparison_columns = [
        comparison_label(condition_a, condition_b)
        for condition_a, condition_b in COMPARISONS
    ]

    output_columns = (
        [
            "Hemisphere",
            "ROI_Name",
        ]
        + comparison_columns
        + [f"N_{col}" for col in comparison_columns]
    )

    df_full = df_full[output_columns].copy()

    df_full.to_csv(OUT_RAW, index=False, encoding="utf-8-sig")

    for col in comparison_columns:

        df_full[col] = df_full[col].apply(
            lambda x: f"{x:.3f}" if pd.notnull(x) else "N/A"
        )

    # --------------------------------------------------------
    # Write CSV files
    # --------------------------------------------------------

    df_summary.to_csv(OUT_SUMMARY, index=False)

    df_full.to_csv(OUT_FULL, index=False)

    # --------------------------------------------------------
    # Finish
    # --------------------------------------------------------

    logger.info(f"Generated: {OUT_SUMMARY}")

    logger.info(f"Generated: {OUT_FULL}")

    logger.info("Finished Cohort 2 DKT ROI correlation analysis")

    print(f"Generated: {OUT_SUMMARY}")

    print(f"Generated: {OUT_FULL}")

    print(f"Run log: {run_log}")

    print(f"Error log: {error_log}")


if __name__ == "__main__":
    build_dkt_roi_correlations()
