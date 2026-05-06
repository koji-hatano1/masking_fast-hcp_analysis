import logging
import os
import pandas as pd
import numpy as np
from scipy import stats


def setup_logger():
    """Set up run and error loggers in the current directory."""
    run_log = "table2_run.log"
    error_log = "table2_error.log"

    logger = logging.getLogger("table2_logger")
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


def safe_pearsonr(x, y, label, logger):
    """Compute Pearson correlation safely."""
    valid = pd.DataFrame({"x": x, "y": y}).dropna()

    if len(valid) < 3:
        logger.warning(f"Insufficient paired data for correlation: {label} | n={len(valid)}")
        return np.nan

    if valid["x"].nunique() < 2 or valid["y"].nunique() < 2:
        logger.warning(f"Constant input detected for correlation: {label}")
        return np.nan

    try:
        r, _ = stats.pearsonr(valid["x"], valid["y"])
        return r
    except Exception as exc:
        logger.warning(f"Pearson correlation failed: {label} | {exc}")
        return np.nan


def generate_tables_final():
    """Generate Table 2 and Supplementary Table S1 from ROI-wise metrics."""
    proposed = "LogHybrid"
    ref_conditions = ["FastSurfer", "FS7", "FS6"]
    target_metric = "Thickness"

    input_csv = "all_subjects_dkt_roi_metrics.csv"
    out_table2 = "Table2_Main_Summary.xlsx"
    out_tables1 = "TableS1_Full_ROI_List.xlsx"

    logger, run_log, error_log = setup_logger()
    logger.info("Started Table 2 and Table S1 generation")

    if not os.path.exists(input_csv):
        logger.warning(f"Missing input file: {input_csv}")
        raise FileNotFoundError(input_csv)

    df = pd.read_csv(input_csv)

    required_cols = ["Subj", "Condition", "Hemi", "ROI_Name", target_metric]
    missing_cols = [col for col in required_cols if col not in df.columns]

    if missing_cols:
        logger.warning(f"Missing required columns: {missing_cols}")
        raise ValueError(f"Missing required columns: {missing_cols}")

    df[target_metric] = pd.to_numeric(df[target_metric], errors="coerce")

    if df[target_metric].isna().any():
        n_nan = df[target_metric].isna().sum()
        logger.warning(f"NaN detected in target metric: {target_metric} | n={n_nan}")

    df["Hemi_ROI"] = df["Hemi"].astype(str) + "_" + df["ROI_Name"].astype(str)

    analysis_conditions = [proposed] + ref_conditions
    df = df[df["Condition"].isin(analysis_conditions)].copy()

    for cond in analysis_conditions:
        n_rows = len(df[df["Condition"] == cond])
        logger.info(f"Rows for {cond}: {n_rows}")
        if n_rows == 0:
            logger.warning(f"No rows found for condition: {cond}")

    duplicate_mask = df.duplicated(subset=["Subj", "Condition", "Hemi_ROI"], keep=False)
    if duplicate_mask.any():
        n_dup = duplicate_mask.sum()
        logger.warning(f"Duplicate rows detected before pivoting: n={n_dup}")

    roi_results = []
    unique_rois = sorted(df["Hemi_ROI"].dropna().unique())

    logger.info(f"Unique ROI count: {len(unique_rois)}")

    for h_roi in unique_rois:
        subset_roi = df[df["Hemi_ROI"] == h_roi]
        roi_corrs = {"ROI": h_roi}

        for ref in ref_conditions:
            subset_pair = subset_roi[subset_roi["Condition"].isin([proposed, ref])]

            df_pivot = subset_pair.pivot_table(
                index=["Subj"],
                columns="Condition",
                values=target_metric,
                aggfunc="mean"
            )

            if proposed not in df_pivot.columns or ref not in df_pivot.columns:
                logger.warning(f"Missing condition in ROI correlation: ROI={h_roi}, ref={ref}")
                roi_corrs[ref] = np.nan
                continue

            r = safe_pearsonr(
                df_pivot[proposed],
                df_pivot[ref],
                f"ROI={h_roi}, {proposed} vs {ref}",
                logger
            )
            roi_corrs[ref] = r

        roi_results.append(roi_corrs)

    df_roi_res = pd.DataFrame(roi_results)

    summary_rows = []
    summary_rows.append(["Category / Analysis"] + ref_conditions)

    overall_row = ["Overall Correlation"]
    for ref in ref_conditions:
        subset_global = df[df["Condition"].isin([proposed, ref])]

        df_global = subset_global.pivot_table(
            index=["Subj", "Hemi_ROI"],
            columns="Condition",
            values=target_metric,
            aggfunc="mean"
        )

        if proposed not in df_global.columns or ref not in df_global.columns:
            logger.warning(f"Missing condition in overall correlation: {proposed} vs {ref}")
            overall_row.append("N/A")
            continue

        r = safe_pearsonr(
            df_global[proposed],
            df_global[ref],
            f"Overall {proposed} vs {ref}",
            logger
        )
        overall_row.append(f"{r:.3f}" if pd.notnull(r) else "N/A")

    summary_rows.append(overall_row)

    mean_row = ["Mean of ROI Correlations"]
    for ref in ref_conditions:
        if ref not in df_roi_res.columns:
            logger.warning(f"Missing reference column in ROI results: {ref}")
            mean_row.append("N/A")
            continue

        m_r = df_roi_res[ref].mean(skipna=True)
        mean_row.append(f"{m_r:.3f}" if pd.notnull(m_r) else "N/A")

    summary_rows.append(mean_row)
    summary_rows.append(["", "", "", ""])

    for ref in ref_conditions:
        if ref not in df_roi_res.columns:
            logger.warning(f"Skipping ranking because reference column is missing: {ref}")
            continue

        df_valid = df_roi_res.dropna(subset=[ref]).copy()

        if len(df_valid) == 0:
            logger.warning(f"No valid ROI correlations for ranking: {proposed} vs {ref}")
            summary_rows.append([f"{proposed} vs {ref}", "", "", ""])
            summary_rows.append(["Rank", "Top 5 Regions (r)", "Bottom 5 Regions (r)", ""])
            summary_rows.append(["N/A", "N/A", "N/A", ""])
            summary_rows.append(["", "", "", ""])
            continue

        df_top = df_valid.sort_values(by=ref, ascending=False).head(5).reset_index(drop=True)
        df_bottom = df_valid.sort_values(by=ref, ascending=True).head(5).reset_index(drop=True)

        n_rank = min(5, len(df_top), len(df_bottom))
        if n_rank < 5:
            logger.warning(f"Fewer than 5 valid ROIs for ranking: {proposed} vs {ref} | n={n_rank}")

        summary_rows.append([f"{proposed} vs {ref}", "", "", ""])
        summary_rows.append(["Rank", "Top 5 Regions (r)", "Bottom 5 Regions (r)", ""])

        for i in range(n_rank):
            top_text = f"{df_top.loc[i, 'ROI']} ({df_top.loc[i, ref]:.3f})"
            bottom_text = f"{df_bottom.loc[i, 'ROI']} ({df_bottom.loc[i, ref]:.3f})"
            summary_rows.append([f"Rank {i + 1}", top_text, bottom_text, ""])

        summary_rows.append(["", "", "", ""])

    df_summary = pd.DataFrame(summary_rows)
    df_summary.to_excel(out_table2, index=False, header=False)

    df_s1_sorted = df_roi_res.sort_values(by="FS6", ascending=True)

    for col in ref_conditions:
        if col in df_s1_sorted.columns:
            df_s1_sorted[col] = df_s1_sorted[col].apply(
                lambda x: f"{x:.3f}" if pd.notnull(x) else "N/A"
            )

    df_s1_sorted = df_s1_sorted.rename(columns={"ROI": "ROI_Name"})
    df_s1_sorted.to_excel(out_tables1, index=False)

    logger.info(f"Generated: {out_table2}")
    logger.info(f"Generated: {out_tables1}")
    logger.info("Finished Table 2 and Table S1 generation")

    print(f"Generated: {out_table2}")
    print(f"Generated: {out_tables1}")
    print(f"Run log: {run_log}")
    print(f"Error log: {error_log}")


if __name__ == "__main__":
    generate_tables_final()
