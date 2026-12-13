#!/usr/bin/env python3
# Summarize Cohort 2 cortical measures, surface distances and ribbon overlap.
# Read subject and pairwise CSV files from dataset/.

import os
import logging
import pandas as pd
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dataset"))
from validate_global_inputs import validate_inputs


def setup_logger(base_dir):
    """Set up run and error loggers."""
    log_dir = os.path.join(base_dir, "./")
    os.makedirs(log_dir, exist_ok=True)

    run_log = os.path.join(log_dir, "global_metrics_cohort2_run.log")

    error_log = os.path.join(log_dir, "global_metrics_cohort2_error.log")

    logger = logging.getLogger("table1_cohort2_logger")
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
                base_dir, "../dataset/" f"comparison_Cohort2_{base_ref}_vs_{target}.csv"
            ),
            os.path.join(
                base_dir, "../dataset/" f"comparison_Cohort2_{target}_vs_{base_ref}.csv"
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
            "WL": (df_geo["Dist_L_White"].mean(skipna=True)),
            "WR": (df_geo["Dist_R_White"].mean(skipna=True)),
            "PL": (df_geo["Dist_L_Pial"].mean(skipna=True)),
            "PR": (df_geo["Dist_R_Pial"].mean(skipna=True)),
            "DT": (
                df_geo[["Dice_L", "Dice_R"]].mean(axis=1, skipna=True).mean(skipna=True)
            ),
            "DL": (df_geo["Dice_L"].mean(skipna=True)),
            "DR": (df_geo["Dice_R"].mean(skipna=True)),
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
            base_dir, "../dataset/" "comparison_Cohort2_LogHybrid_vs_LogStrip.csv"
        ),
        os.path.join(
            base_dir, "../dataset/" "comparison_Cohort2_LogStrip_vs_LogHybrid.csv"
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
        "WL": (df_geo["Dist_L_White"].mean(skipna=True)),
        "WR": (df_geo["Dist_R_White"].mean(skipna=True)),
        "PL": (df_geo["Dist_L_Pial"].mean(skipna=True)),
        "PR": (df_geo["Dist_R_Pial"].mean(skipna=True)),
        "DT": (
            df_geo[["Dice_L", "Dice_R"]].mean(axis=1, skipna=True).mean(skipna=True)
        ),
        "DL": (df_geo["Dice_L"].mean(skipna=True)),
        "DR": (df_geo["Dice_R"].mean(skipna=True)),
    }

    logger.info(
        f"Loaded direct LogHybrid vs LogStrip comparison " f"from {selected_file}"
    )

    return result


def build_global_metrics():
    """Generate Cohort 2 summary table."""

    methods = [
        "FastSurfer",
        "LogStrip",
        "LogHybrid",
    ]

    # FastSurfer is the common processing baseline for
    # surface geometry and ribbon overlap comparisons.
    base_ref = "FastSurfer"

    base_dir = os.path.dirname(__file__)
    validate_inputs(Path(base_dir) / "../dataset", "Cohort2", methods, runtime=False)

    data_path = os.path.join(base_dir, "../dataset/master_dataset_Cohort2.csv")

    logger, run_log, error_log = setup_logger(base_dir)

    logger.info("Started Cohort 2 table generation")

    logger.info(
        "FastSurfer is the common baseline for " "geometry and overlap comparisons"
    )

    df = safe_read_csv(data_path, logger)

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

    # Main geometric comparisons against FastSurfer.
    geo_results = load_geometry_results(base_dir, methods, base_ref, logger)

    # Additional direct masking-strategy comparison.
    hybrid_strip_results = load_loghybrid_vs_logstrip(base_dir, logger)

    def get_mean_sd(cond, metric, precision=3):
        """Format descriptive value as mean ± SD."""

        try:

            mean_value = summary.loc[cond, (metric, "mean")]

            sd_value = summary.loc[cond, (metric, "std")]

            if pd.isna(mean_value) or pd.isna(sd_value):

                logger.warning(f"Mean or SD is NaN: " f"{cond}, {metric}")

                return "---"

            return f"{mean_value:.{precision}f} " f"± {sd_value:.{precision}f}"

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

    # ========================================================
    # Cohort 2 summary table
    # ========================================================

    data = [
        [
            "(A) Cortical Measures",
            "",
            "",
            "",
        ],
        [
            "  Mean Cortical Thickness (mm)",
            get_mean_sd("FastSurfer", "Thick_Mean"),
            get_mean_sd("LogStrip", "Thick_Mean"),
            get_mean_sd("LogHybrid", "Thick_Mean"),
        ],
        [
            "  Mean Myelin Value",
            get_mean_sd("FastSurfer", "MyelinBC_Mean"),
            get_mean_sd("LogStrip", "MyelinBC_Mean"),
            get_mean_sd("LogHybrid", "MyelinBC_Mean"),
        ],
        [
            "  Myelin Spatial CV (%)",
            get_mean_sd("FastSurfer", "Myelin_CV"),
            get_mean_sd("LogStrip", "Myelin_CV"),
            get_mean_sd("LogHybrid", "Myelin_CV"),
        ],
        [
            "(B) Surface Geometry vs FastSurfer",
            "",
            "",
            "",
        ],
        [
            "  White Surface L (mm)",
            "---",
            get_geo_value("LogStrip", "WL"),
            get_geo_value("LogHybrid", "WL"),
        ],
        [
            "  White Surface R (mm)",
            "---",
            get_geo_value("LogStrip", "WR"),
            get_geo_value("LogHybrid", "WR"),
        ],
        [
            "  Pial Surface L (mm)",
            "---",
            get_geo_value("LogStrip", "PL"),
            get_geo_value("LogHybrid", "PL"),
        ],
        [
            "  Pial Surface R (mm)",
            "---",
            get_geo_value("LogStrip", "PR"),
            get_geo_value("LogHybrid", "PR"),
        ],
        [
            "(C) Ribbon Overlap vs FastSurfer",
            "",
            "",
            "",
        ],
        [
            "  Dice Bilateral",
            "---",
            get_dice_total("LogStrip"),
            get_dice_total("LogHybrid"),
        ],
        [
            "  Dice L",
            "---",
            get_geo_value("LogStrip", "DL", precision=4),
            get_geo_value("LogHybrid", "DL", precision=4),
        ],
        [
            "  Dice R",
            "---",
            get_geo_value("LogStrip", "DR", precision=4),
            get_geo_value("LogHybrid", "DR", precision=4),
        ],
    ]

    df_out = pd.DataFrame(
        data,
        columns=[
            "Category / Pipeline",
            "FastSurfer",
            "LogStrip",
            "LogHybrid",
        ],
    )

    out_path = os.path.join(base_dir, "global_metrics_Cohort2.xlsx")

    df_out.to_excel(out_path, index=False)

    # Export the direct comparison separately.

    direct_out_path = os.path.join(
        base_dir, "global_metrics_Cohort2_LogHybrid_vs_LogStrip.csv"
    )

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

    logger.info(f"Cohort 2 table generated: {out_path}")

    logger.info("Finished Cohort 2 table generation")

    print(f"Cohort 2 table generated: {out_path}")

    if hybrid_strip_results is not None:

        print("Direct LogHybrid vs LogStrip results generated: " f"{direct_out_path}")

    print(f"Run log: {run_log}")

    print(f"Error log: {error_log}")


if __name__ == "__main__":
    build_global_metrics()
