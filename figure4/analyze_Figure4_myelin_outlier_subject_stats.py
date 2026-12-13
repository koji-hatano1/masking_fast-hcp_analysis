#!/usr/bin/env python3
"""Compare whole-cortex outlier fractions from subject-level outlier_summary.csv files.

Apply Holm correction to the three paired comparisons in each cohort.
"""

import argparse
import csv
import logging
import sys
from pathlib import Path

import numpy as np
from scipy import stats

DEFAULT_BASE_DIR = Path(__file__).resolve().parent
INPUT_SUBDIR = "WholeCortex_Outliers_ConditionSpecific"
OUTPUT_SUBDIR = "Figure4_Myelin_Outlier_Subject_Statistics"
MEASURE = "MyelinMap_BC"
ALPHA = 0.05

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from subject_ids import load_subjects

COHORTS = {
    "C1": load_subjects("C1"),
    "C2": load_subjects("C2"),
}
CONDITIONS = ("FastSurfer", "LogStrip", "LogHybrid")
COMPARISONS = (
    ("FastSurfer", "LogStrip"),
    ("FastSurfer", "LogHybrid"),
    ("LogStrip", "LogHybrid"),
)
SUBJECT_COLUMNS = (
    "Cohort",
    "Subject",
    "Condition",
    "Valid_vertices",
    "Outlier_vertices",
    "Outlier_fraction_percent",
)
STAT_COLUMNS = (
    "Cohort",
    "Comparison",
    "Reference",
    "Comparator",
    "N",
    "Reference_mean_percent",
    "Reference_SD_percent",
    "Comparator_mean_percent",
    "Comparator_SD_percent",
    "Mean_paired_difference_pp",
    "SD_paired_difference_pp",
    "CI95_lower_pp",
    "CI95_upper_pp",
    "Paired_t",
    "DF",
    "P_two_sided",
    "P_Holm",
    "Significant_Holm_0_05",
    "Cohens_dz",
    "N_reference_greater",
    "N_equal",
    "N_reference_less",
)


def setup_logger(output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("figure4_myelin_subject_statistics")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    formatter = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    for handler in (
        logging.StreamHandler(sys.stdout),
        logging.FileHandler(
            output_dir / "Figure4_subject_stats_run.log", mode="w", encoding="utf-8"
        ),
    ):
        handler.setFormatter(formatter)
        logger.addHandler(handler)
    return logger


def write_csv(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def load_cohort(base_dir, cohort, expected_subjects):
    path = base_dir / INPUT_SUBDIR / cohort / MEASURE / "outlier_summary.csv"
    if not path.is_file():
        raise FileNotFoundError(f"Missing subject-level outlier summary: {path}")
    required = {
        "Cohort",
        "Measure",
        "Subject",
        "Condition",
        "Valid_vertices",
        "Outlier_vertices",
        "Outlier_fraction",
    }
    data = {}
    with path.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if not required.issubset(set(reader.fieldnames or ())):
            raise ValueError(f"Unexpected CSV columns in {path}: {reader.fieldnames}")
        for line_number, row in enumerate(reader, start=2):
            if row["Measure"] != MEASURE:
                raise ValueError(f"Unexpected measure at {path}:{line_number}")
            if row["Cohort"] != cohort:
                raise ValueError(f"Unexpected cohort at {path}:{line_number}")
            if row["Condition"] not in CONDITIONS:
                continue
            subject = row["Subject"].strip()
            condition = row["Condition"].strip()
            if subject not in expected_subjects:
                raise ValueError(
                    f"Unexpected subject {subject} at {path}:{line_number}"
                )
            key = (subject, condition)
            if key in data:
                raise ValueError(f"Duplicate subject-condition row {key} in {path}")
            valid = int(row["Valid_vertices"])
            outliers = int(row["Outlier_vertices"])
            fraction = float(row["Outlier_fraction"])
            if not (valid > 0 and 0 <= outliers <= valid):
                raise ValueError(f"Invalid vertex counts in {path}:{line_number}")
            if not (np.isfinite(fraction) and 0 <= fraction <= 1):
                raise ValueError(f"Invalid outlier fraction in {path}:{line_number}")
            if not np.isclose(fraction, outliers / valid, rtol=0, atol=1e-8):
                raise ValueError(
                    f"Fraction and counts disagree in {path}:{line_number}"
                )
            data[key] = (valid, outliers, 100.0 * outliers / valid)

    expected = {
        (subject, condition)
        for subject in expected_subjects
        for condition in CONDITIONS
    }
    missing = sorted(expected - set(data))
    if missing:
        raise ValueError(
            f"Missing {len(missing)} paired observations in {path}: {missing}"
        )
    if len(data) != len(expected):
        raise ValueError(f"Unexpected number of subject-condition rows: {path}")

    rows = []
    for subject in expected_subjects:
        for condition in CONDITIONS:
            valid, outliers, percentage = data[(subject, condition)]
            rows.append(
                {
                    "Cohort": cohort,
                    "Subject": subject,
                    "Condition": condition,
                    "Valid_vertices": valid,
                    "Outlier_vertices": outliers,
                    "Outlier_fraction_percent": percentage,
                }
            )
    return data, rows, path


def describe(x):
    return float(np.mean(x)), float(np.std(x, ddof=1))


def paired_comparison(cohort, data, subjects, reference, comparator):
    a = np.array([data[(s, reference)][2] for s in subjects], dtype=float)
    b = np.array([data[(s, comparator)][2] for s in subjects], dtype=float)
    delta = a - b
    n = len(delta)
    mean_a, sd_a = describe(a)
    mean_b, sd_b = describe(b)
    mean_d, sd_d = describe(delta)
    if sd_d == 0:
        # A paired t statistic requires nonzero variance of the differences.
        t_value = p_value = dz = float("nan")
        ci_lower = ci_upper = float("nan")
    else:
        t_value = float(mean_d / (sd_d / np.sqrt(n)))
        p_value = float(2.0 * stats.t.sf(abs(t_value), df=n - 1))
        margin = float(stats.t.ppf(1 - ALPHA / 2, n - 1) * sd_d / np.sqrt(n))
        ci_lower, ci_upper = mean_d - margin, mean_d + margin
        dz = mean_d / sd_d
    return {
        "Cohort": cohort,
        "Comparison": f"{reference} - {comparator}",
        "Reference": reference,
        "Comparator": comparator,
        "N": n,
        "Reference_mean_percent": mean_a,
        "Reference_SD_percent": sd_a,
        "Comparator_mean_percent": mean_b,
        "Comparator_SD_percent": sd_b,
        "Mean_paired_difference_pp": mean_d,
        "SD_paired_difference_pp": sd_d,
        "CI95_lower_pp": ci_lower,
        "CI95_upper_pp": ci_upper,
        "Paired_t": t_value,
        "DF": n - 1,
        "P_two_sided": p_value,
        "P_Holm": float("nan"),
        "Significant_Holm_0_05": "NA",
        "Cohens_dz": dz,
        "N_reference_greater": int(np.count_nonzero(delta > 0)),
        "N_equal": int(np.count_nonzero(delta == 0)),
        "N_reference_less": int(np.count_nonzero(delta < 0)),
    }


def apply_holm(rows):
    # Adjust the three pairwise comparisons within each cohort.
    if any(not np.isfinite(row["P_two_sided"]) for row in rows):
        raise ValueError("A paired t-test is undefined; see log and paired differences")
    ordered = sorted(range(len(rows)), key=lambda i: rows[i]["P_two_sided"])
    running_max = 0.0
    m = len(rows)
    for rank, index in enumerate(ordered):
        adjusted = min(1.0, (m - rank) * rows[index]["P_two_sided"])
        running_max = max(running_max, adjusted)
        rows[index]["P_Holm"] = running_max
        rows[index]["Significant_Holm_0_05"] = "Yes" if running_max < ALPHA else "No"


def fmt(x, digits=4):
    return f"{x:.{digits}f}" if np.isfinite(x) else "NA"


def make_report(rows, sources):
    text = [
        "Figure 4: Subject-level MyelinMap_BC outlier fraction comparisons",
        "=" * 72,
        "Input: original make_Figure4_myelin_outlier_frequency.py outlier_summary.csv files.",
        "Outlier definition: individual condition-specific median + 5 * 1.4826 * MAD.",
        "Denominator: positive, finite cortical vertices within each subject-condition.",
        "Unit of analysis: participant.",
        "Statistic: two-sided paired t-test on percentage-point within-subject differences.",
        "Multiplicity: Holm adjustment across 3 comparisons WITHIN each cohort.",
        "Positive differences indicate a higher outlier percentage in the reference condition.",
        "Confidence intervals: two-sided 95% paired t intervals (unadjusted).",
        "Significance threshold: Holm-adjusted p < 0.05.",
        "",
    ]
    for cohort in COHORTS:
        text += [f"{cohort} source: {sources[cohort]}", ""]
        for row in rows:
            if row["Cohort"] != cohort:
                continue
            text += [
                f"{row['Comparison']} (n={row['N']})",
                f"  Mean +/- SD (%): {row['Reference']}: "
                f"{fmt(row['Reference_mean_percent'])} +/- {fmt(row['Reference_SD_percent'])}; "
                f"{row['Comparator']}: "
                f"{fmt(row['Comparator_mean_percent'])} +/- {fmt(row['Comparator_SD_percent'])}",
                f"  Paired difference (pp): {fmt(row['Mean_paired_difference_pp'])} "
                f"[95% CI {fmt(row['CI95_lower_pp'])}, {fmt(row['CI95_upper_pp'])}]",
                f"  t({row['DF']})={fmt(row['Paired_t'])}; "
                f"p={fmt(row['P_two_sided'], 7)}; "
                f"Holm p={fmt(row['P_Holm'], 7)}; "
                f"Cohen dz={fmt(row['Cohens_dz'])}",
                f"  Paired directions (greater/equal/less): "
                f"{row['N_reference_greater']}/{row['N_equal']}/{row['N_reference_less']}",
                f"  Holm-adjusted p < 0.05: {row['Significant_Holm_0_05']}",
                "",
            ]
    return "\n".join(text) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--base-dir",
        type=Path,
        default=DEFAULT_BASE_DIR,
        help="Figure 4 working directory containing WholeCortex_Outliers_ConditionSpecific",
    )
    args = parser.parse_args()
    base_dir = args.base_dir.expanduser().resolve()
    out_dir = base_dir / OUTPUT_SUBDIR
    logger = setup_logger(out_dir)
    logger.info("Reading original subject summaries under %s", base_dir)
    subject_rows, results, sources = [], [], {}
    try:
        for cohort, subjects in COHORTS.items():
            data, rows, source = load_cohort(base_dir, cohort, subjects)
            sources[cohort] = source
            subject_rows.extend(rows)
            cohort_results = [
                paired_comparison(cohort, data, subjects, *pair) for pair in COMPARISONS
            ]
            apply_holm(cohort_results)
            results.extend(cohort_results)
            logger.info(
                "%s: validated %d subjects and %d conditions",
                cohort,
                len(subjects),
                len(CONDITIONS),
            )
        write_csv(
            out_dir / "Figure4_subject_outlier_fractions.csv",
            SUBJECT_COLUMNS,
            subject_rows,
        )
        write_csv(out_dir / "Figure4_paired_statistics.csv", STAT_COLUMNS, results)
        report = out_dir / "Figure4_paired_statistics_report.txt"
        report.write_text(make_report(results, sources), encoding="utf-8")
        logger.info("Saved: %s", out_dir)
        logger.info(
            "Statistics: %d comparisons; subject rows: %d",
            len(results),
            len(subject_rows),
        )
    except (OSError, ValueError, KeyError) as exc:
        logger.error("Analysis stopped without producing statistics: %s", exc)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
