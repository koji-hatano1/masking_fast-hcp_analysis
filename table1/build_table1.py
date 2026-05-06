import os
import logging
import pandas as pd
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
    error_handler.setFormatter(logging.Formatter("[%(asctime)s] [%(levelname)s] %(message)s"))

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
    """Return significance marker from paired t-test against the baseline."""
    base_data = (
        df[df["Condition"] == base_ref]
        .sort_values(["Subj", "Hemi"])[["Subj", "Hemi", metric]]
        .rename(columns={metric: "base"})
    )

    comp_data = (
        df[df["Condition"] == cond]
        .sort_values(["Subj", "Hemi"])[["Subj", "Hemi", metric]]
        .rename(columns={metric: "comp"})
    )

    merged = pd.merge(base_data, comp_data, on=["Subj", "Hemi"], how="inner")
    merged = merged.dropna(subset=["base", "comp"])

    if len(merged) < 2:
        logger.warning(f"Insufficient paired data for t-test: {cond} vs {base_ref}, metric={metric}")
        return ""

    try:
        _, p_value = stats.ttest_rel(merged["base"], merged["comp"], nan_policy="omit")
    except Exception as exc:
        logger.warning(f"Paired t-test failed: {cond} vs {base_ref}, metric={metric} | {exc}")
        return ""

    if pd.isna(p_value):
        logger.warning(f"Paired t-test returned NaN: {cond} vs {base_ref}, metric={metric}")
        return ""

    if p_value < 0.001:
        return "†"
    if p_value < 0.05:
        return "*"
    return ""


def load_geometry_results(base_dir, methods, base_ref, logger):
    """Load geometric fidelity and Dice results relative to the baseline."""
    geo_results = {}

    for target in methods:
        if target == base_ref:
            continue

        candidate_files = [
            os.path.join(base_dir, f"../dataset/comparison_{base_ref}_vs_{target}.csv"),
            os.path.join(base_dir, f"../dataset/comparison_{target}_vs_{base_ref}.csv"),
        ]

        selected_file = None
        for filepath in candidate_files:
            if os.path.exists(filepath):
                selected_file = filepath
                break

        if selected_file is None:
            logger.warning(f"Missing geometry comparison CSV for {target} vs {base_ref}")
            continue

        try:
            df_geo = pd.read_csv(selected_file).sort_values(["Subj"])
        except Exception as exc:
            logger.warning(f"Failed to read geometry CSV: {selected_file} | {exc}")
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
            logger.warning(f"Missing columns in geometry CSV: {selected_file} | {missing_cols}")
            continue

        numeric_cols = [col for col in required_cols if col != "Subj"]
        for col in numeric_cols:
            df_geo[col] = pd.to_numeric(df_geo[col], errors="coerce")
            if df_geo[col].isna().any():
                logger.warning(f"NaN detected in geometry column: {selected_file} | {col}")

        geo_results[target] = {
            "WL": df_geo["Dist_L_White"].mean(skipna=True),
            "WR": df_geo["Dist_R_White"].mean(skipna=True),
            "PL": df_geo["Dist_L_Pial"].mean(skipna=True),
            "PR": df_geo["Dist_R_Pial"].mean(skipna=True),
            "DT": df_geo[["Dice_L", "Dice_R"]].mean(axis=1, skipna=True).mean(skipna=True),
            "DL": df_geo["Dice_L"].mean(skipna=True),
            "DR": df_geo["Dice_R"].mean(skipna=True),
        }

        logger.info(f"Loaded geometry results: {target} vs {base_ref} from {selected_file}")

    return geo_results


def generate_table1():
    """Generate Table 1 for the manuscript."""
    methods = ["LogHybrid", "FastSurfer", "FS7", "FS6"]
    base_ref = "FS6"

    base_dir = os.path.dirname(__file__)

    data_path = os.path.join(base_dir, "../dataset/master_dataset_all_subjects.csv")
    runtime_path = os.path.join(base_dir, "../dataset/runtime_summary.csv")

    logger, run_log, error_log = setup_logger(base_dir)

    logger.info("Started Table 1 generation")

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
        logger.warning(f"Missing columns in master dataset: {missing_cols}")
        raise ValueError(f"Missing columns in master dataset: {missing_cols}")

    df = df[df["Condition"].isin(methods)].copy()

    numeric_cols = ["Thick_Mean", "Thick_SD", "MyelinBC_Mean", "MyelinBC_SD"]
    for col in numeric_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")
        if df[col].isna().any():
            logger.warning(f"NaN detected in master dataset column: {col}")

    for cond in methods:
        n_rows = len(df[df["Condition"] == cond])
        logger.info(f"Rows for {cond}: {n_rows}")
        if n_rows == 0:
            logger.warning(f"No rows found for condition: {cond}")

    df["Thick_CV"] = (df["Thick_SD"] / df["Thick_Mean"]) * 100
    df["Myelin_CV"] = (df["MyelinBC_SD"] / df["MyelinBC_Mean"]) * 100

    summary = df.groupby("Condition").agg({
        "Thick_Mean": ["mean", "std"],
        "Thick_CV": ["mean"],
        "MyelinBC_Mean": ["mean", "std"],
        "Myelin_CV": ["mean"],
    })

    stats_res = {}
    metrics = ["Thick_Mean", "Thick_CV", "MyelinBC_Mean", "Myelin_CV"]

    for metric in metrics:
        for cond in methods:
            if cond == base_ref:
                continue
            stats_res[(cond, metric)] = paired_marker(df, cond, base_ref, metric, logger)

    geo_results = load_geometry_results(base_dir, methods, base_ref, logger)

    def get_mean_row(cond, metric):
        try:
            value = summary.loc[cond, (metric, "mean")]
            mark = stats_res.get((cond, metric), "")
            return f"{value:.3f}{mark}"
        except Exception:
            logger.warning(f"Failed to format mean row: {cond}, {metric}")
            return "---"

    def get_sd_row(cond, metric):
        try:
            value = summary.loc[cond, (metric, "std")]
            return f"{value:.3f}"
        except Exception:
            logger.warning(f"Failed to format SD row: {cond}, {metric}")
            return "---"

    def get_single_row(cond, metric):
        try:
            value = summary.loc[cond, (metric, "mean")]
            mark = stats_res.get((cond, metric), "")
            return f"{value:.3f}{mark}"
        except Exception:
            logger.warning(f"Failed to format single row: {cond}, {metric}")
            return "---"

    def get_geo_value(target, key, precision=3):
        if target == base_ref or target not in geo_results:
            return "---"

        value = geo_results[target].get(key)
        if pd.isna(value):
            logger.warning(f"Geometry value is NaN: {target}, {key}")
            return "---"

        return f"{value:.{precision}f}"

    def get_dice_total(target):
        if target == base_ref or target not in geo_results:
            return "---"

        value = geo_results[target].get("DT")
        if pd.isna(value):
            logger.warning(f"Dice total is NaN: {target}")
            return "---"

        return f"{value:.4f}"

    def get_runtime_minutes(cond, col_name):
        try:
            value = runtime_df.loc[cond, col_name] / 60
            return f"{value:.1f}"
        except Exception:
            logger.warning(f"Runtime value missing: {cond}, {col_name}")
            return "---"

    def get_total_reduction(cond):
        if cond == base_ref:
            return "---"

        try:
            base_total = runtime_df.loc[base_ref, "Total_sec"]
            cond_total = runtime_df.loc[cond, "Total_sec"]
            reduction = (1 - cond_total / base_total) * 100
            return f"{reduction:.1f}%"
        except Exception:
            logger.warning(f"Total reduction calculation failed: {cond}")
            return "---"

    data = [
        ["(A) Reliability Metrics", "", "", "", ""],
        ["  Thickness Mean (mm)", get_mean_row("LogHybrid", "Thick_Mean"), get_mean_row("FastSurfer", "Thick_Mean"), get_mean_row("FS7", "Thick_Mean"), get_mean_row("FS6", "Thick_Mean")],
        ["  Thickness SD (mm)", get_sd_row("LogHybrid", "Thick_Mean"), get_sd_row("FastSurfer", "Thick_Mean"), get_sd_row("FS7", "Thick_Mean"), get_sd_row("FS6", "Thick_Mean")],
        ["  Thickness CV (%)", get_single_row("LogHybrid", "Thick_CV"), get_single_row("FastSurfer", "Thick_CV"), get_single_row("FS7", "Thick_CV"), get_single_row("FS6", "Thick_CV")],
        ["  Myelin Mean", get_mean_row("LogHybrid", "MyelinBC_Mean"), get_mean_row("FastSurfer", "MyelinBC_Mean"), get_mean_row("FS7", "MyelinBC_Mean"), get_mean_row("FS6", "MyelinBC_Mean")],
        ["  Myelin SD", get_sd_row("LogHybrid", "MyelinBC_Mean"), get_sd_row("FastSurfer", "MyelinBC_Mean"), get_sd_row("FS7", "MyelinBC_Mean"), get_sd_row("FS6", "MyelinBC_Mean")],
        ["  Myelin CV (%)", get_single_row("LogHybrid", "Myelin_CV"), get_single_row("FastSurfer", "Myelin_CV"), get_single_row("FS7", "Myelin_CV"), get_single_row("FS6", "Myelin_CV")],

        ["(B) Geometric Fidelity", "", "", "", ""],
        ["  White Surf L (mm)", get_geo_value("LogHybrid", "WL"), get_geo_value("FastSurfer", "WL"), get_geo_value("FS7", "WL"), "---"],
        ["  White Surf R (mm)", get_geo_value("LogHybrid", "WR"), get_geo_value("FastSurfer", "WR"), get_geo_value("FS7", "WR"), "---"],
        ["  Pial Surf L (mm)", get_geo_value("LogHybrid", "PL"), get_geo_value("FastSurfer", "PL"), get_geo_value("FS7", "PL"), "---"],
        ["  Pial Surf R (mm)", get_geo_value("LogHybrid", "PR"), get_geo_value("FastSurfer", "PR"), get_geo_value("FS7", "PR"), "---"],

        ["(C) Overlap", "", "", "", ""],
        ["  Dice Total", get_dice_total("LogHybrid"), get_dice_total("FastSurfer"), get_dice_total("FS7"), "---"],
        ["  Dice L", get_geo_value("LogHybrid", "DL", precision=4), get_geo_value("FastSurfer", "DL", precision=4), get_geo_value("FS7", "DL", precision=4), "---"],
        ["  Dice R", get_geo_value("LogHybrid", "DR", precision=4), get_geo_value("FastSurfer", "DR", precision=4), get_geo_value("FS7", precision=4, key="DR"), "---"],

        ["(D) Computational Efficiency", "", "", "", ""],
        ["  FS-stage Time (min)", get_runtime_minutes("LogHybrid", "FS_sec"), get_runtime_minutes("FastSurfer", "FS_sec"), get_runtime_minutes("FS7", "FS_sec"), get_runtime_minutes("FS6", "FS_sec")],
        ["  Total Time (min)", get_runtime_minutes("LogHybrid", "Total_sec"), get_runtime_minutes("FastSurfer", "Total_sec"), get_runtime_minutes("FS7", "Total_sec"), get_runtime_minutes("FS6", "Total_sec")],
        ["  Total Reduction (%)", get_total_reduction("LogHybrid"), get_total_reduction("FastSurfer"), get_total_reduction("FS7"), get_total_reduction("FS6")],
    ]

    df_out = pd.DataFrame(data, columns=["Category / Pipeline"] + methods)

    out_path = os.path.join(base_dir, "Table1.xlsx")
    df_out.to_excel(out_path, index=False)

    logger.info(f"Table 1 generated: {out_path}")
    logger.info("Finished Table 1 generation")

    print(f"Table 1 generated: {out_path}")
    print(f"Run log: {run_log}")
    print(f"Error log: {error_log}")


if __name__ == "__main__":
    generate_table1()
