#!/usr/bin/env python3
# Build Table 1 from Cohort 1 measurements and processing times.
# Geometry uses FastSurfer as the reference. Runtime reduction uses FS6.
# Paired tests use participant-level bilateral means.

import os
import logging
import pandas as pd
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dataset"))
from validate_global_inputs import validate_inputs
from scipy import stats


def setup_logger(base_dir):
    """Set up run and error loggers."""
    log_dir = os.path.join(base_dir, "./")
    os.makedirs(log_dir, exist_ok=True)

    run_log = os.path.join(log_dir, "table1_run.log")
    error_log = os.path.join(log_dir, "table1_error.log")

    logger = logging.getLogger("table1_logger")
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


def safe_read_csv(path, logger):
    """Read a CSV file with existence checking."""
    if not os.path.exists(path):
        logger.warning(f"Missing input file: {path}")
        raise FileNotFoundError(path)

    try:
        return pd.read_csv(path)
    except Exception as exc:
        logger.warning(f"Failed to read CSV: {path} | {exc}")
        raise


def paired_marker(df, cond, base_ref, metric, logger):
    """
    Perform an exploratory paired two-sided t-test.

    Left and right hemisphere values are averaged within
    each subject before matching subjects across conditions.

    Return:
        dagger: p < 0.001
        *:      p < 0.05
        empty:  otherwise
    """
    if cond == base_ref:
        return ""

    subject_means = df.groupby(["Condition", "Subj"])[metric].mean().reset_index()

    base_data = subject_means[subject_means["Condition"] == base_ref][
        ["Subj", metric]
    ].rename(columns={metric: "base"})

    comp_data = subject_means[subject_means["Condition"] == cond][
        ["Subj", metric]
    ].rename(columns={metric: "comp"})

    merged = pd.merge(base_data, comp_data, on="Subj", how="inner").dropna(
        subset=["base", "comp"]
    )

    if len(merged) < 2:
        logger.warning(
            f"Insufficient paired subjects for t-test: "
            f"{cond} vs {base_ref}, metric={metric}"
        )
        return ""

    try:
        _, p_value = stats.ttest_rel(merged["base"], merged["comp"], nan_policy="omit")
    except Exception as exc:
        logger.warning(
            f"Paired t-test failed: " f"{cond} vs {base_ref}, metric={metric} | {exc}"
        )
        return ""

    if pd.isna(p_value):
        logger.warning(
            f"Paired t-test returned NaN: " f"{cond} vs {base_ref}, metric={metric}"
        )
        return ""

    logger.info(
        f"Exploratory paired t-test: "
        f"{cond} vs {base_ref} | "
        f"metric={metric} | "
        f"n={len(merged)} | "
        f"p={p_value:.6g}"
    )

    if p_value < 0.001:
        return "†"
    if p_value < 0.05:
        return "*"
    return ""


def load_geometry_results(base_dir, methods, base_ref, logger):
    """
    Load geometric distance and ribbon Dice results relative
    to the common FastSurfer baseline.
    """
    geo_results = {}

    for target in methods:
        if target == base_ref:
            continue

        candidate_files = [
            os.path.join(
                base_dir,
                f"../dataset/" f"comparison_Cohort1_{base_ref}_vs_{target}.csv",
            ),
            os.path.join(
                base_dir,
                f"../dataset/" f"comparison_Cohort1_{target}_vs_{base_ref}.csv",
            ),
        ]

        selected_file = None

        for filepath in candidate_files:
            if os.path.exists(filepath):
                selected_file = filepath
                break

        if selected_file is None:
            logger.warning(
                f"Missing geometry comparison CSV for " f"{target} vs {base_ref}"
            )
            continue

        try:
            df_geo = pd.read_csv(selected_file).sort_values(["Subj"])
        except Exception as exc:
            logger.warning(f"Failed to read geometry CSV: " f"{selected_file} | {exc}")
            continue

        required_cols = [
            "Subj",
            "Dice_L",
            "Dice_R",
            "Dist_L_Pial",
            "Dist_R_Pial",
            "Dist_L_White",
            "Dist_R_White",
        ]

        missing_cols = [col for col in required_cols if col not in df_geo.columns]

        if missing_cols:
            logger.warning(
                f"Missing columns in geometry CSV: " f"{selected_file} | {missing_cols}"
            )
            continue

        numeric_cols = [col for col in required_cols if col != "Subj"]

        for col in numeric_cols:
            df_geo[col] = pd.to_numeric(df_geo[col], errors="coerce")

            if df_geo[col].isna().any():
                logger.warning(
                    f"NaN detected in geometry column: " f"{selected_file} | {col}"
                )

        geo_results[target] = {
            "WL": df_geo["Dist_L_White"].mean(skipna=True),
            "WR": df_geo["Dist_R_White"].mean(skipna=True),
            "PL": df_geo["Dist_L_Pial"].mean(skipna=True),
            "PR": df_geo["Dist_R_Pial"].mean(skipna=True),
            "DT": (
                df_geo[["Dice_L", "Dice_R"]].mean(axis=1, skipna=True).mean(skipna=True)
            ),
            "DL": df_geo["Dice_L"].mean(skipna=True),
            "DR": df_geo["Dice_R"].mean(skipna=True),
        }

        logger.info(
            f"Loaded geometry results: "
            f"{target} vs {base_ref} "
            f"from {selected_file}"
        )

    return geo_results


def load_loghybrid_vs_logstrip(base_dir, logger):
    """Load the direct LogHybrid vs LogStrip comparison."""
    candidate_files = [
        os.path.join(
            base_dir, "../dataset/" "comparison_Cohort1_LogHybrid_vs_LogStrip.csv"
        ),
        os.path.join(
            base_dir, "../dataset/" "comparison_Cohort1_LogStrip_vs_LogHybrid.csv"
        ),
    ]

    selected_file = None

    for filepath in candidate_files:
        if os.path.exists(filepath):
            selected_file = filepath
            break

    if selected_file is None:
        logger.warning("Missing direct LogHybrid vs LogStrip comparison CSV")
        return None

    try:
        df_geo = pd.read_csv(selected_file).sort_values(["Subj"])
    except Exception as exc:
        logger.warning(
            f"Failed to read direct LogHybrid vs LogStrip CSV: "
            f"{selected_file} | {exc}"
        )
        return None

    required_cols = [
        "Subj",
        "Dice_L",
        "Dice_R",
        "Dist_L_Pial",
        "Dist_R_Pial",
        "Dist_L_White",
        "Dist_R_White",
    ]

    missing_cols = [col for col in required_cols if col not in df_geo.columns]

    if missing_cols:
        logger.warning(
            f"Missing columns in direct LogHybrid vs LogStrip CSV: "
            f"{selected_file} | {missing_cols}"
        )
        return None

    numeric_cols = [col for col in required_cols if col != "Subj"]

    for col in numeric_cols:
        df_geo[col] = pd.to_numeric(df_geo[col], errors="coerce")

        if df_geo[col].isna().any():
            logger.warning(
                f"NaN detected in direct comparison column: " f"{selected_file} | {col}"
            )

    result = {
        "WL": df_geo["Dist_L_White"].mean(skipna=True),
        "WR": df_geo["Dist_R_White"].mean(skipna=True),
        "PL": df_geo["Dist_L_Pial"].mean(skipna=True),
        "PR": df_geo["Dist_R_Pial"].mean(skipna=True),
        "DT": (
            df_geo[["Dice_L", "Dice_R"]].mean(axis=1, skipna=True).mean(skipna=True)
        ),
        "DL": df_geo["Dice_L"].mean(skipna=True),
        "DR": df_geo["Dice_R"].mean(skipna=True),
    }

    logger.info(
        f"Loaded direct LogHybrid vs LogStrip comparison " f"from {selected_file}"
    )

    return result


def generate_table1():
    """Generate Table 1 for Cohort 1."""

    methods = [
        "FastSurfer",
        "LogStrip",
        "LogHybrid",
        "FS6",
    ]

    # FastSurfer is the common processing baseline for
    # surface geometry and ribbon overlap comparisons.
    base_ref = "FastSurfer"

    base_dir = os.path.dirname(__file__)
    validate_inputs(Path(base_dir) / "../dataset", "Cohort1", methods, runtime=True)

    data_path = os.path.join(base_dir, "../dataset/master_dataset_Cohort1.csv")

    runtime_path = os.path.join(base_dir, "../dataset/runtime_summary.csv")

    logger, run_log, error_log = setup_logger(base_dir)

    logger.info("Started Table 1 generation")
    logger.info(
        "FastSurfer is the common baseline for " "geometry and overlap comparisons"
    )

    df = safe_read_csv(data_path, logger)

    runtime_df = safe_read_csv(runtime_path, logger).set_index("Condition")

    required_cols = [
        "Subj",
        "Condition",
        "Hemi",
        "Thick_Mean",
        "Thick_SD",
        "MyelinBC_Mean",
        "MyelinBC_SD",
    ]

    missing_cols = [col for col in required_cols if col not in df.columns]

    if missing_cols:
        logger.warning(f"Missing columns in master dataset: " f"{missing_cols}")
        raise ValueError(f"Missing columns in master dataset: " f"{missing_cols}")

    df = df[df["Condition"].isin(methods)].copy()

    numeric_cols = [
        "Thick_Mean",
        "Thick_SD",
        "MyelinBC_Mean",
        "MyelinBC_SD",
    ]

    for col in numeric_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")

        if df[col].isna().any():
            logger.warning(f"NaN detected in master dataset column: {col}")

    for cond in methods:
        n_rows = len(df[df["Condition"] == cond])

        logger.info(f"Rows for {cond}: {n_rows}")

        if n_rows == 0:
            logger.warning(f"No rows found for condition: {cond}")

    # Within-map spatial coefficient of variation.
    df["Myelin_CV"] = (df["MyelinBC_SD"] / df["MyelinBC_Mean"]) * 100

    # Descriptive summaries.
    summary = df.groupby("Condition").agg(
        {
            "Thick_Mean": ["mean", "std"],
            "MyelinBC_Mean": ["mean", "std"],
            "Myelin_CV": ["mean", "std"],
        }
    )

    # Exploratory paired t-tests against FastSurfer.
    # Tests use subject-level bilateral means (n = 10).
    stats_res = {}

    test_metrics = [
        "Thick_Mean",
        "MyelinBC_Mean",
        "Myelin_CV",
    ]

    for metric in test_metrics:
        for cond in methods:
            if cond == base_ref:
                continue

            stats_res[(cond, metric)] = paired_marker(
                df, cond, base_ref, metric, logger
            )

    # Main geometric comparisons against FastSurfer.
    geo_results = load_geometry_results(base_dir, methods, base_ref, logger)

    # Additional direct masking-strategy comparison.
    hybrid_strip_results = load_loghybrid_vs_logstrip(base_dir, logger)

    def get_mean_sd(cond, metric, precision=3):
        """Format descriptive value as mean ± SD with marker."""
        try:
            mean_value = summary.loc[cond, (metric, "mean")]

            sd_value = summary.loc[cond, (metric, "std")]

            if pd.isna(mean_value) or pd.isna(sd_value):
                logger.warning(f"Mean or SD is NaN: " f"{cond}, {metric}")
                return "---"

            mark = stats_res.get((cond, metric), "")

            return f"{mean_value:.{precision}f} " f"± {sd_value:.{precision}f}{mark}"

        except Exception as exc:
            logger.warning(f"Failed to format mean ± SD: " f"{cond}, {metric} | {exc}")
            return "---"

    def get_geo_value(target, key, precision=3):
        """Return geometry value relative to FastSurfer."""
        if target == base_ref:
            return "---"

        if target not in geo_results:
            return "---"

        value = geo_results[target].get(key)

        if pd.isna(value):
            logger.warning(f"Geometry value is NaN: " f"{target}, {key}")
            return "---"

        return f"{value:.{precision}f}"

    def get_dice_total(target):
        """Return bilateral mean ribbon Dice."""
        if target == base_ref:
            return "---"

        if target not in geo_results:
            return "---"

        value = geo_results[target].get("DT")

        if pd.isna(value):
            logger.warning(f"Dice total is NaN: {target}")
            return "---"

        return f"{value:.4f}"

    def get_runtime_minutes(cond, col_name):
        """Return runtime in minutes."""
        try:
            value = runtime_df.loc[cond, col_name] / 60

            return f"{value:.1f}"

        except Exception as exc:
            logger.warning(f"Runtime value missing: " f"{cond}, {col_name} | {exc}")
            return "---"

    def get_total_reduction(cond):
        """Return total runtime reduction relative to FS6."""
        if cond == "FS6":
            return "---"

        try:
            fs6_total = runtime_df.loc["FS6", "Total_sec"]

            cond_total = runtime_df.loc[cond, "Total_sec"]

            reduction = (1 - cond_total / fs6_total) * 100

            return f"{reduction:.1f}%"

        except Exception as exc:
            logger.warning(f"Total reduction calculation failed: " f"{cond} | {exc}")
            return "---"

    # ========================================================
    # Main Table 1
    # ========================================================

    data = [
        [
            "(A) Cortical Measures",
            "",
            "",
            "",
            "",
        ],
        [
            "  Mean Cortical Thickness (mm)",
            get_mean_sd("FastSurfer", "Thick_Mean"),
            get_mean_sd("LogStrip", "Thick_Mean"),
            get_mean_sd("LogHybrid", "Thick_Mean"),
            get_mean_sd("FS6", "Thick_Mean"),
        ],
        [
            "  Mean Myelin Value",
            get_mean_sd("FastSurfer", "MyelinBC_Mean"),
            get_mean_sd("LogStrip", "MyelinBC_Mean"),
            get_mean_sd("LogHybrid", "MyelinBC_Mean"),
            get_mean_sd("FS6", "MyelinBC_Mean"),
        ],
        [
            "  Myelin Spatial CV (%)",
            get_mean_sd("FastSurfer", "Myelin_CV"),
            get_mean_sd("LogStrip", "Myelin_CV"),
            get_mean_sd("LogHybrid", "Myelin_CV"),
            get_mean_sd("FS6", "Myelin_CV"),
        ],
        [
            "(B) Surface Geometry vs FastSurfer",
            "",
            "",
            "",
            "",
        ],
        [
            "  White Surface L (mm)",
            "---",
            get_geo_value("LogStrip", "WL"),
            get_geo_value("LogHybrid", "WL"),
            get_geo_value("FS6", "WL"),
        ],
        [
            "  White Surface R (mm)",
            "---",
            get_geo_value("LogStrip", "WR"),
            get_geo_value("LogHybrid", "WR"),
            get_geo_value("FS6", "WR"),
        ],
        [
            "  Pial Surface L (mm)",
            "---",
            get_geo_value("LogStrip", "PL"),
            get_geo_value("LogHybrid", "PL"),
            get_geo_value("FS6", "PL"),
        ],
        [
            "  Pial Surface R (mm)",
            "---",
            get_geo_value("LogStrip", "PR"),
            get_geo_value("LogHybrid", "PR"),
            get_geo_value("FS6", "PR"),
        ],
        [
            "(C) Ribbon Overlap vs FastSurfer",
            "",
            "",
            "",
            "",
        ],
        [
            "  Dice Bilateral",
            "---",
            get_dice_total("LogStrip"),
            get_dice_total("LogHybrid"),
            get_dice_total("FS6"),
        ],
        [
            "  Dice L",
            "---",
            get_geo_value("LogStrip", "DL", precision=4),
            get_geo_value("LogHybrid", "DL", precision=4),
            get_geo_value("FS6", "DL", precision=4),
        ],
        [
            "  Dice R",
            "---",
            get_geo_value("LogStrip", "DR", precision=4),
            get_geo_value("LogHybrid", "DR", precision=4),
            get_geo_value("FS6", "DR", precision=4),
        ],
        [
            "(D) Computational Efficiency",
            "",
            "",
            "",
            "",
        ],
        [
            "  FS-stage Time (min)",
            get_runtime_minutes("FastSurfer", "FS_sec"),
            get_runtime_minutes("LogStrip", "FS_sec"),
            get_runtime_minutes("LogHybrid", "FS_sec"),
            get_runtime_minutes("FS6", "FS_sec"),
        ],
        [
            "  Total Time (min)",
            get_runtime_minutes("FastSurfer", "Total_sec"),
            get_runtime_minutes("LogStrip", "Total_sec"),
            get_runtime_minutes("LogHybrid", "Total_sec"),
            get_runtime_minutes("FS6", "Total_sec"),
        ],
        [
            "  Total Reduction vs FS6 (%)",
            get_total_reduction("FastSurfer"),
            get_total_reduction("LogStrip"),
            get_total_reduction("LogHybrid"),
            "---",
        ],
    ]

    df_out = pd.DataFrame(
        data,
        columns=[
            "Category / Pipeline",
            "FastSurfer",
            "LogStrip",
            "LogHybrid",
            "FS6",
        ],
    )

    out_path = os.path.join(base_dir, "Table1.csv")

    df_out.to_csv(out_path, index=False, encoding="utf-8-sig")

    # Export the direct comparison separately.

    direct_out_path = os.path.join(base_dir, "Table1_LogHybrid_vs_LogStrip.csv")

    if hybrid_strip_results is not None:

        direct_data = [
            [
                "White Surface L (mm)",
                hybrid_strip_results["WL"],
            ],
            [
                "White Surface R (mm)",
                hybrid_strip_results["WR"],
            ],
            [
                "Pial Surface L (mm)",
                hybrid_strip_results["PL"],
            ],
            [
                "Pial Surface R (mm)",
                hybrid_strip_results["PR"],
            ],
            [
                "Dice Bilateral",
                hybrid_strip_results["DT"],
            ],
            [
                "Dice L",
                hybrid_strip_results["DL"],
            ],
            [
                "Dice R",
                hybrid_strip_results["DR"],
            ],
        ]

        direct_df = pd.DataFrame(
            direct_data,
            columns=[
                "Metric",
                "LogHybrid_vs_LogStrip",
            ],
        )

        direct_df.to_csv(direct_out_path, index=False)

        logger.info(
            f"Direct LogHybrid vs LogStrip results generated: " f"{direct_out_path}"
        )

    else:

        logger.warning(
            "Direct LogHybrid vs LogStrip output was not "
            "generated because the comparison CSV was unavailable"
        )

    logger.info(f"Table 1 generated: {out_path}")

    logger.info("Finished Table 1 generation")

    print(f"Table 1 generated: {out_path}")

    if hybrid_strip_results is not None:
        print("Direct LogHybrid vs LogStrip results generated: " f"{direct_out_path}")

    print(f"Run log: {run_log}")

    print(f"Error log: {error_log}")


if __name__ == "__main__":
    generate_table1()
