#!/usr/bin/env python3
"""Compare paired outlier fractions in 62 DKT regions using individual binary masks.

Apply Benjamini-Hochberg and Holm corrections to 186 tests per cohort.
"""

import argparse
import csv
import logging
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy import stats

DEFAULT_BASE = Path(__file__).resolve().parent
DEFAULT_DKT = Path("/home/monster/DKT40JT/fsaverage.aparc.DKT40JT.32k_fs_LR.dlabel.nii")
INPUT_SUBDIR = "WholeCortex_Outliers_ConditionSpecific"
OUTPUT_SUBDIR = "Figure4_DKT_Subject_Statistics"
MEASURE = "MyelinMap_BC"
SURFACE_VERTICES = 32492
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
HEMIS = {
    "L": "CIFTI_STRUCTURE_CORTEX_LEFT",
    "R": "CIFTI_STRUCTURE_CORTEX_RIGHT",
}
DKT_ROIS = (
    "caudalanteriorcingulate caudalmiddlefrontal cuneus entorhinal fusiform "
    "inferiorparietal inferiortemporal isthmuscingulate lateraloccipital "
    "lateralorbitofrontal lingual medialorbitofrontal middletemporal "
    "parahippocampal paracentral parsopercularis parsorbitalis "
    "parstriangularis pericalcarine postcentral posteriorcingulate precentral "
    "precuneus rostralanteriorcingulate rostralmiddlefrontal superiorfrontal "
    "superiorparietal superiortemporal supramarginal transversetemporal insula"
).split()

SUBJECT_FIELDS = (
    "Cohort",
    "Subject",
    "Condition",
    "Hemi",
    "ROI",
    "ROI_vertices",
    "Outlier_vertices",
    "Outlier_fraction_percent",
)
STATS_FIELDS = (
    "Cohort",
    "Hemi",
    "ROI",
    "ROI_vertices",
    "Reference",
    "Comparator",
    "N",
    "Reference_mean_percent",
    "Reference_SD_percent",
    "Comparator_mean_percent",
    "Comparator_SD_percent",
    "Mean_difference_pp",
    "SD_difference_pp",
    "CI95_lower_pp",
    "CI95_upper_pp",
    "Paired_t",
    "DF",
    "P_two_sided",
    "P_FDR_BH",
    "P_Holm",
    "Significant_FDR_0_05",
    "Significant_Holm_0_05",
    "Cohens_dz",
    "N_reference_greater",
    "N_equal",
    "N_reference_less",
    "Test_status",
)


def setup_logger(out_dir):
    out_dir.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("figure4_dkt_subject_stats")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    formatter = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    for handler in (
        logging.StreamHandler(sys.stdout),
        logging.FileHandler(
            out_dir / "Figure4_DKT_stats_run.log",
            mode="w",
            encoding="utf-8",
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


def cortex_models(axis):
    result = {}
    for structure, slc, model in axis.iter_structures():
        for hemi, expected in HEMIS.items():
            if structure != expected:
                continue
            if hemi in result:
                raise ValueError(f"Duplicate cortical model: {hemi}")
            vertices = np.asarray(model.vertex, dtype=int)
            nvertex = int(model.nvertices[structure])
            if nvertex != SURFACE_VERTICES:
                raise ValueError(f"Unexpected {hemi} surface size: {nvertex}")
            if np.any(vertices < 0) or np.any(vertices >= nvertex):
                raise ValueError(f"Out-of-range {hemi} surface vertices")
            if len(np.unique(vertices)) != len(vertices):
                raise ValueError(f"Duplicate {hemi} surface vertices")
            result[hemi] = (slc, vertices)

    if set(result) != set(HEMIS):
        raise ValueError(f"Expected left/right cortex, found {sorted(result)}")
    return result


def read_common_dkt(path):
    if not path.is_file():
        raise FileNotFoundError(f"Common DKT atlas not found: {path}")

    img = nib.load(str(path))
    axis = img.header.get_axis(0)
    if not isinstance(axis, nib.cifti2.cifti2_axes.LabelAxis) or img.shape[0] != 1:
        raise ValueError("Common atlas must contain one CIFTI dense-label map")

    models = cortex_models(img.header.get_axis(1))
    values = np.asarray(img.dataobj)[0]
    label_names = {
        int(key): str(value[0]).strip() for key, value in axis.label[0].items()
    }

    rois = {}
    for hemi, (slc, vertices) in models.items():
        labels = np.asarray(values[slc], dtype=int)
        for roi in DKT_ROIS:
            label_keys = [
                key for key, name in label_names.items() if name == f"{hemi}_{roi}"
            ]
            if len(label_keys) != 1:
                raise ValueError(
                    f"Expected one DKT label {hemi}_{roi}: " f"{label_keys}"
                )

            chosen = vertices[labels == label_keys[0]]
            if chosen.size == 0:
                raise ValueError(f"Empty DKT region: {hemi}_{roi}")
            rois[(hemi, roi)] = chosen

    return rois, models


def read_subject_mask(path, atlas_models):
    if not path.is_file():
        raise FileNotFoundError(f"Missing subject outlier mask: {path}")

    img = nib.load(str(path))
    if not isinstance(img, nib.Cifti2Image) or img.shape[0] != 1:
        raise ValueError(f"Expected single-map CIFTI: {path}")

    names = [str(name) for name in img.header.get_axis(0).name]
    if names != ["Outlier_binary"]:
        raise ValueError(f"Unexpected scalar name {names}: {path}")

    data = np.asarray(img.dataobj)[0]
    models = cortex_models(img.header.get_axis(1))
    full = {}

    for hemi in HEMIS:
        slc, vertices = models[hemi]
        atlas_vertices = atlas_models[hemi][1]

        if not np.array_equal(vertices, atlas_vertices):
            raise ValueError(
                "CIFTI cortical vertex order differs " f"from atlas: {path} ({hemi})"
            )

        values = np.asarray(data[slc], dtype=float)

        if not np.all(np.isfinite(values)) or not np.all((values == 0) | (values == 1)):
            raise ValueError(f"Outlier mask is not binary: {path} ({hemi})")

        vector = np.full(SURFACE_VERTICES, np.nan, dtype=float)
        vector[vertices] = values
        full[hemi] = vector

    return full


def collect_subject_data(base, atlas_rois, atlas_models, logger):
    rows = []
    values = {}

    for cohort, subjects in COHORTS.items():
        for subject in subjects:
            for condition in CONDITIONS:
                path = (
                    base
                    / INPUT_SUBDIR
                    / cohort
                    / MEASURE
                    / f"{subject}.{condition}.outlier_mask."
                    "32k_fs_LR.dscalar.nii"
                )

                masks = read_subject_mask(path, atlas_models)

                for hemi, roi in atlas_rois:
                    vertices = atlas_rois[(hemi, roi)]
                    selected = masks[hemi][vertices]

                    if not np.all(np.isfinite(selected)):
                        raise ValueError(
                            "Atlas ROI has unrepresented vertices: "
                            f"{path} {hemi}_{roi}"
                        )

                    outliers = int(np.count_nonzero(selected == 1))
                    percent = 100.0 * outliers / len(vertices)

                    key = (cohort, subject, condition, hemi, roi)
                    values[key] = percent

                    rows.append(
                        {
                            "Cohort": cohort,
                            "Subject": subject,
                            "Condition": condition,
                            "Hemi": hemi,
                            "ROI": roi,
                            "ROI_vertices": len(vertices),
                            "Outlier_vertices": outliers,
                            "Outlier_fraction_percent": percent,
                        }
                    )

            logger.info("%s %s: validated 3 outlier masks", cohort, subject)

    return rows, values


def compare_roi(cohort, subjects, hemi, roi, nvertices, reference, comparator, values):
    a = np.array([values[(cohort, s, reference, hemi, roi)] for s in subjects])
    b = np.array([values[(cohort, s, comparator, hemi, roi)] for s in subjects])

    d = a - b
    n = len(d)

    mean_a = float(a.mean())
    mean_b = float(b.mean())
    sd_a = float(a.std(ddof=1))
    sd_b = float(b.std(ddof=1))
    mean_d = float(d.mean())
    sd_d = float(d.std(ddof=1))

    if sd_d == 0 and mean_d == 0:
        t_value = 0.0
        p = 1.0
        lower = 0.0
        upper = 0.0
        dz = 0.0
        status = "all_equal"

    elif sd_d == 0:
        t_value = float("nan")
        lower = float("nan")
        upper = float("nan")
        dz = float("nan")
        p = float("nan")
        status = "constant_nonzero_difference"

    else:
        t_value = float(mean_d / (sd_d / np.sqrt(n)))
        p = float(2.0 * stats.t.sf(abs(t_value), df=n - 1))
        margin = float(stats.t.ppf(1.0 - ALPHA / 2.0, df=n - 1) * sd_d / np.sqrt(n))
        lower = mean_d - margin
        upper = mean_d + margin
        dz = mean_d / sd_d
        status = "ok"

    return {
        "Cohort": cohort,
        "Hemi": hemi,
        "ROI": roi,
        "ROI_vertices": nvertices,
        "Reference": reference,
        "Comparator": comparator,
        "N": n,
        "Reference_mean_percent": mean_a,
        "Reference_SD_percent": sd_a,
        "Comparator_mean_percent": mean_b,
        "Comparator_SD_percent": sd_b,
        "Mean_difference_pp": mean_d,
        "SD_difference_pp": sd_d,
        "CI95_lower_pp": lower,
        "CI95_upper_pp": upper,
        "Paired_t": t_value,
        "DF": n - 1,
        "P_two_sided": p,
        "P_FDR_BH": float("nan"),
        "P_Holm": float("nan"),
        "Significant_FDR_0_05": "NA",
        "Significant_Holm_0_05": "NA",
        "Cohens_dz": dz,
        "N_reference_greater": int(np.count_nonzero(d > 0)),
        "N_equal": int(np.count_nonzero(d == 0)),
        "N_reference_less": int(np.count_nonzero(d < 0)),
        "Test_status": status,
    }


def adjust_pvalues(rows):
    # Correct all 186 ROI-comparison tests within each cohort.
    m = len(rows)
    valid = [i for i, row in enumerate(rows) if np.isfinite(row["P_two_sided"])]

    if len(valid) != m:
        raise ValueError(
            "Undefined ROI t-test: review constant " "nonzero paired differences"
        )

    ordered = sorted(valid, key=lambda i: rows[i]["P_two_sided"])

    holm_running = 0.0
    for rank, index in enumerate(ordered):
        holm_running = max(
            holm_running, min(1.0, (m - rank) * rows[index]["P_two_sided"])
        )
        rows[index]["P_Holm"] = holm_running

    bh_running = 1.0
    for rank in range(m - 1, -1, -1):
        index = ordered[rank]
        bh_running = min(
            bh_running, min(1.0, rows[index]["P_two_sided"] * m / (rank + 1))
        )
        rows[index]["P_FDR_BH"] = bh_running

    for row in rows:
        row["Significant_FDR_0_05"] = "Yes" if row["P_FDR_BH"] < ALPHA else "No"
        row["Significant_Holm_0_05"] = "Yes" if row["P_Holm"] < ALPHA else "No"


def fmt(value, digits=5):
    return f"{value:.{digits}f}" if np.isfinite(value) else "NA"


def create_report(stats_rows, atlas_path):
    lines = [
        "Figure 4: Subject-level common-DKT " "MyelinMap_BC outlier comparisons",
        "=" * 76,
        f"Common DKT: {atlas_path}",
        "Input: existing subject-specific " "Outlier_binary CIFTI maps.",
        "Outliers: condition-specific, subject-specific " "median + 5 * 1.4826 * MAD.",
        "Fixed atlas ROI vertices are identical across " "all subjects and conditions.",
        "ROI fraction = 100 * number of positive "
        "outlier vertices / DKT ROI vertices.",
        "Statistical unit: participant (paired).",
        "Each cohort: 62 ROI x 3 comparisons = " "186 two-sided paired t-tests.",
        "Multiple testing: Benjamini-Hochberg and Holm across 186 tests per cohort.",
        "95% CIs for paired differences are unadjusted.",
        "Positive difference: reference condition " "has more outlier vertices.",
        "All-equal paired differences: p=1; "
        "zero-variance nonzero differences: error.",
        "",
    ]

    for cohort in COHORTS:
        lines.append(f"{cohort} (n={len(COHORTS[cohort])})")

        for reference, comparator in COMPARISONS:
            subset = [
                r
                for r in stats_rows
                if r["Cohort"] == cohort
                and r["Reference"] == reference
                and r["Comparator"] == comparator
            ]

            significant = [r for r in subset if r["Significant_FDR_0_05"] == "Yes"]
            positive = [r for r in significant if r["Mean_difference_pp"] > 0]
            negative = [r for r in significant if r["Mean_difference_pp"] < 0]

            lines.append(
                f"  {reference} - {comparator}: "
                f"{len(significant)} / 62 FDR-significant "
                f"(positive={len(positive)}, "
                f"negative={len(negative)})"
            )

            for row in sorted(
                significant,
                key=lambda r: (
                    -abs(r["Mean_difference_pp"]),
                    r["Hemi"],
                    r["ROI"],
                ),
            ):
                lines.append(
                    f"    {row['Hemi']}_{row['ROI']}: "
                    f"diff={fmt(row['Mean_difference_pp'], 4)} pp; "
                    f"95%CI=[{fmt(row['CI95_lower_pp'], 4)}, "
                    f"{fmt(row['CI95_upper_pp'], 4)}]; "
                    f"p={fmt(row['P_two_sided'], 7)}, "
                    f"FDR={fmt(row['P_FDR_BH'], 7)}, "
                    f"Holm={fmt(row['P_Holm'], 7)}"
                )

        lines.append("")

    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--base-dir",
        type=Path,
        default=DEFAULT_BASE,
    )
    parser.add_argument(
        "--dkt",
        type=Path,
        default=DEFAULT_DKT,
    )
    args = parser.parse_args()

    base = args.base_dir.expanduser().resolve()
    atlas_path = args.dkt.expanduser().resolve()
    out_dir = base / OUTPUT_SUBDIR
    logger = setup_logger(out_dir)

    try:
        rois, atlas_models = read_common_dkt(atlas_path)
        logger.info("Loaded common DKT atlas: %d ROIs", len(rois))

        subject_rows, values = collect_subject_data(base, rois, atlas_models, logger)

        stats_rows = []
        for cohort, subjects in COHORTS.items():
            cohort_rows = [
                compare_roi(
                    cohort,
                    subjects,
                    hemi,
                    roi,
                    len(vertices),
                    reference,
                    comparator,
                    values,
                )
                for (hemi, roi), vertices in rois.items()
                for reference, comparator in COMPARISONS
            ]

            if len(cohort_rows) != 62 * len(COMPARISONS):
                raise ValueError("Unexpected number of ROI comparisons: " f"{cohort}")

            adjust_pvalues(cohort_rows)
            stats_rows.extend(cohort_rows)

            logger.info(
                "%s: %d ROI comparison tests",
                cohort,
                len(cohort_rows),
            )

        significant_rows = [r for r in stats_rows if r["Significant_FDR_0_05"] == "Yes"]

        write_csv(
            out_dir / "Figure4_DKT_subject_fractions.csv",
            SUBJECT_FIELDS,
            subject_rows,
        )
        write_csv(
            out_dir / "Figure4_DKT_paired_statistics.csv",
            STATS_FIELDS,
            stats_rows,
        )
        write_csv(
            out_dir / "Figure4_DKT_FDR_significant_regions.csv",
            STATS_FIELDS,
            significant_rows,
        )

        (out_dir / "Figure4_DKT_statistics_report.txt").write_text(
            create_report(stats_rows, atlas_path),
            encoding="utf-8",
        )

        logger.info(
            "Completed: %d subject ROI rows, " "%d comparisons, %d FDR-significant",
            len(subject_rows),
            len(stats_rows),
            len(significant_rows),
        )
        logger.info(
            "Output directory: %s",
            out_dir,
        )
        return 0

    except (OSError, ValueError, KeyError, IndexError) as exc:
        logger.error(
            "Analysis stopped: %s",
            exc,
        )
        return 1


if __name__ == "__main__":
    sys.exit(main())
