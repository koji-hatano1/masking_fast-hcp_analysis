#!/usr/bin/env python3
"""Summarize vertex-wise outlier frequencies by region using a common DKT atlas."""

import csv
import logging
import sys
from pathlib import Path
from figure4_run_check import require_complete

try:
    import nibabel as nib
    import numpy as np
except ImportError as exc:
    raise SystemExit(f"Missing dependency: {exc}. Install numpy and nibabel.")

BASE_DIR = Path(__file__).resolve().parent
FREQUENCY_DIR = BASE_DIR / "WholeCortex_Outliers_ConditionSpecific"
DKT_PATH = Path("/home/monster/DKT40JT/fsaverage.aparc.DKT40JT.32k_fs_LR.dlabel.nii")
OUTPUT_DIR = BASE_DIR / "Figure4_DKT_Common_Regions"
MEASURE = "MyelinMap_BC"
N_VERTICES = 32492
COHORTS = {"C1": 10, "C2": 20}
CONDITIONS = {
    "C1": ("FastSurfer", "LogStrip", "LogHybrid", "FS6"),
    "C2": ("FastSurfer", "LogStrip", "LogHybrid"),
}
HEMIS = {"L": "CIFTI_STRUCTURE_CORTEX_LEFT", "R": "CIFTI_STRUCTURE_CORTEX_RIGHT"}
FREQUENCY_THRESHOLD = 0.0
HIGH_FREQUENCY_THRESHOLD = 50.0
TOP_N = 10

DKT_ROIS = (
    "caudalanteriorcingulate caudalmiddlefrontal cuneus entorhinal fusiform "
    "inferiorparietal inferiortemporal isthmuscingulate lateraloccipital "
    "lateralorbitofrontal lingual medialorbitofrontal middletemporal "
    "parahippocampal paracentral parsopercularis parsorbitalis "
    "parstriangularis pericalcarine postcentral posteriorcingulate precentral "
    "precuneus rostralanteriorcingulate rostralmiddlefrontal superiorfrontal "
    "superiorparietal superiortemporal supramarginal transversetemporal insula"
).split()

SUMMARY_COLUMNS = [
    "Cohort",
    "Condition",
    "Hemi",
    "ROI",
    "ROI_vertices",
    "Positive_vertices",
    "Positive_percent",
    "Mean_frequency_percent",
    "Max_frequency_percent",
    "High_frequency_vertices",
    "High_frequency_percent",
]
COMPARISON_COLUMNS = [
    "Cohort",
    "Hemi",
    "ROI",
    "Comparator",
    "ROI_vertices",
    "FastSurfer_positive_percent",
    "Comparator_positive_percent",
    "Difference_positive_pp",
    "FastSurfer_mean_frequency_percent",
    "Comparator_mean_frequency_percent",
    "Difference_mean_frequency_pp",
    "FastSurfer_high_frequency_percent",
    "Comparator_high_frequency_percent",
    "Difference_high_frequency_pp",
]
ERROR_COLUMNS = ["Cohort", "Condition", "Error"]


def setup_logger():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("figure4_common_dkt")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    formatter = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    for handler in (
        logging.StreamHandler(sys.stdout),
        logging.FileHandler(
            OUTPUT_DIR / "Figure4_DKT_run.log", mode="w", encoding="utf-8"
        ),
    ):
        handler.setFormatter(formatter)
        logger.addHandler(handler)
    return logger


def write_csv(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def get_cortex_models(axis):
    models = {}
    for structure, slc, model in axis.iter_structures():
        for hemi, expected in HEMIS.items():
            if structure == expected:
                if hemi in models:
                    raise ValueError(f"Duplicate cortical structure: {structure}")
                vertices = np.asarray(model.vertex, dtype=int)
                total = int(model.nvertices[structure])
                if total != N_VERTICES:
                    raise ValueError(f"Unexpected surface size for {hemi}: {total}")
                if np.any(vertices < 0) or np.any(vertices >= total):
                    raise ValueError(f"Invalid vertex indices for {hemi}")
                if np.unique(vertices).size != vertices.size:
                    raise ValueError(f"Duplicate vertex indices for {hemi}")
                models[hemi] = (slc, vertices)
    if set(models) != set(HEMIS):
        raise ValueError(f"Expected both cortical hemispheres, found {list(models)}")
    return models


def load_common_dkt():
    if not DKT_PATH.is_file():
        raise FileNotFoundError(f"Common DKT not found: {DKT_PATH}")
    img = nib.load(str(DKT_PATH))
    if img.ndim != 2 or img.shape[0] != 1:
        raise ValueError(f"Expected one dense-label map: {DKT_PATH}")
    label_axis = img.header.get_axis(0)
    brain_axis = img.header.get_axis(1)
    if not isinstance(label_axis, nib.cifti2.cifti2_axes.LabelAxis):
        raise ValueError(f"Not a CIFTI dense-label map: {DKT_PATH}")
    models = get_cortex_models(brain_axis)
    table = label_axis.label[0]
    names = {int(key): str(value[0]).strip() for key, value in table.items()}
    data = np.asarray(img.dataobj)[0].astype(int)
    labels = {}
    for hemi, (slc, vertices) in models.items():
        full = np.zeros(N_VERTICES, dtype=int)
        full[vertices] = data[slc]
        labels[hemi] = full
        for roi in DKT_ROIS:
            matches = [key for key, name in names.items() if name == f"{hemi}_{roi}"]
            if len(matches) != 1:
                raise ValueError(
                    f"Expected one label for {hemi}_{roi}; found {matches}"
                )
            if not np.any(full[vertices] == matches[0]):
                raise ValueError(f"No vertices for {hemi}_{roi}")
    return labels, names, models


def load_frequency(cohort, condition, dkt_models):
    n = COHORTS[cohort]
    path = (
        FREQUENCY_DIR
        / cohort
        / MEASURE
        / f"{condition}.outlier_frequency_n{n}.32k_fs_LR.dscalar.nii"
    )
    if not path.is_file():
        raise FileNotFoundError(f"Frequency map not found: {path}")
    img = nib.load(str(path))
    scalar_axis = img.header.get_axis(0)
    names = list(scalar_axis.name)
    if "Percent_subjects_outlier" not in names:
        raise ValueError(f"Missing Percent_subjects_outlier in {path}; found {names}")
    data = np.asarray(img.dataobj)[names.index("Percent_subjects_outlier")]
    models = get_cortex_models(img.header.get_axis(1))
    result = {}
    for hemi in HEMIS:
        dkt_vertices = dkt_models[hemi][1]
        slc, vertices = models[hemi]
        if not np.array_equal(dkt_vertices, vertices):
            raise ValueError(
                f"CIFTI vertex order differs from common DKT: {path} ({hemi})"
            )
        values = np.full(N_VERTICES, np.nan, dtype=float)
        values[vertices] = data[slc]
        if not np.all(np.isfinite(values[vertices])):
            raise ValueError(f"Non-finite cortical frequencies: {path} ({hemi})")
        if np.any((values[vertices] < 0) | (values[vertices] > 100)):
            raise ValueError(f"Frequency outside 0–100%: {path} ({hemi})")
        result[hemi] = values
    return result


def compute_rows(cohort, condition, frequency, labels, names):
    rows = []
    for hemi in HEMIS:
        for roi in DKT_ROIS:
            keys = [key for key, name in names.items() if name == f"{hemi}_{roi}"]
            key = keys[0]
            mask = (labels[hemi] == key) & np.isfinite(frequency[hemi])
            count = int(np.count_nonzero(mask))
            if count == 0:
                raise ValueError(f"Empty DKT ROI: {hemi}_{roi}")
            values = frequency[hemi][mask]
            positive = int(np.count_nonzero(values > FREQUENCY_THRESHOLD))
            high = int(np.count_nonzero(values >= HIGH_FREQUENCY_THRESHOLD))
            rows.append(
                {
                    "Cohort": cohort,
                    "Condition": condition,
                    "Hemi": hemi,
                    "ROI": roi,
                    "ROI_vertices": count,
                    "Positive_vertices": positive,
                    "Positive_percent": round(100 * positive / count, 4),
                    "Mean_frequency_percent": round(float(np.mean(values)), 4),
                    "Max_frequency_percent": round(float(np.max(values)), 4),
                    "High_frequency_vertices": high,
                    "High_frequency_percent": round(100 * high / count, 4),
                }
            )
    return rows


def compare_rows(summary_rows):
    lookup = {
        (r["Cohort"], r["Condition"], r["Hemi"], r["ROI"]): r for r in summary_rows
    }
    result = []
    for cohort in COHORTS:
        for hemi in HEMIS:
            for roi in DKT_ROIS:
                fs = lookup.get((cohort, "FastSurfer", hemi, roi))
                if fs is None:
                    continue
                for comparator in ("LogStrip", "LogHybrid"):
                    other = lookup.get((cohort, comparator, hemi, roi))
                    if other is None:
                        continue
                    if fs["ROI_vertices"] != other["ROI_vertices"]:
                        raise ValueError(f"ROI size mismatch: {cohort} {hemi}_{roi}")
                    result.append(
                        {
                            "Cohort": cohort,
                            "Hemi": hemi,
                            "ROI": roi,
                            "Comparator": comparator,
                            "ROI_vertices": fs["ROI_vertices"],
                            "FastSurfer_positive_percent": fs["Positive_percent"],
                            "Comparator_positive_percent": other["Positive_percent"],
                            "Difference_positive_pp": round(
                                fs["Positive_percent"] - other["Positive_percent"], 4
                            ),
                            "FastSurfer_mean_frequency_percent": fs[
                                "Mean_frequency_percent"
                            ],
                            "Comparator_mean_frequency_percent": other[
                                "Mean_frequency_percent"
                            ],
                            "Difference_mean_frequency_pp": round(
                                fs["Mean_frequency_percent"]
                                - other["Mean_frequency_percent"],
                                4,
                            ),
                            "FastSurfer_high_frequency_percent": fs[
                                "High_frequency_percent"
                            ],
                            "Comparator_high_frequency_percent": other[
                                "High_frequency_percent"
                            ],
                            "Difference_high_frequency_pp": round(
                                fs["High_frequency_percent"]
                                - other["High_frequency_percent"],
                                4,
                            ),
                        }
                    )
    return result


def write_report(summary_rows, comparison_rows, logger):
    lines = [
        "Figure 4: Common DKT40JT regional overlap of MyelinMap_BC outlier-frequency maps",
        "=" * 78,
        f"Common DKT: {DKT_PATH}",
        "Input: existing group-level Percent_subjects_outlier CIFTI maps.",
        "All conditions use the same fsaverage-derived fsLR32k DKT vertex sets.",
        "Positive vertex: group outlier frequency > 0%.",
        f"High-frequency vertex: group outlier frequency >= {HIGH_FREQUENCY_THRESHOLD:g}%.",
        "Mean frequency includes zero-frequency vertices within each DKT ROI.",
        "Differences are FastSurfer minus comparator, in percentage points.",
        "Regional summaries use the group frequency maps.",
        "",
    ]
    for cohort in COHORTS:
        for condition in CONDITIONS[cohort]:
            rows = [
                r
                for r in summary_rows
                if r["Cohort"] == cohort and r["Condition"] == condition
            ]
            ranked = sorted(
                rows,
                key=lambda r: (
                    -r["Mean_frequency_percent"],
                    -r["Positive_percent"],
                    r["Hemi"],
                    r["ROI"],
                ),
            )
            lines.append(f"{cohort} / {condition}: highest mean outlier frequency")
            for i, row in enumerate(ranked[:TOP_N], 1):
                lines.append(
                    f"  {i:2d}. {row['Hemi']}_{row['ROI']}: "
                    f"mean={row['Mean_frequency_percent']:.2f}%, "
                    f"positive area={row['Positive_percent']:.2f}%, "
                    f"high-frequency area={row['High_frequency_percent']:.2f}%"
                )
            lines.append("")
        for comparator in ("LogStrip", "LogHybrid"):
            rows = [
                r
                for r in comparison_rows
                if r["Cohort"] == cohort and r["Comparator"] == comparator
            ]
            ranked = sorted(
                rows, key=lambda r: (-r["Difference_positive_pp"], r["Hemi"], r["ROI"])
            )
            lines.append(
                f"{cohort} / FastSurfer minus {comparator}: largest positive-area differences"
            )
            for i, row in enumerate(ranked[:TOP_N], 1):
                lines.append(
                    f"  {i:2d}. {row['Hemi']}_{row['ROI']}: "
                    f"difference={row['Difference_positive_pp']:+.2f} pp, "
                    f"FastSurfer={row['FastSurfer_positive_percent']:.2f}%, "
                    f"{comparator}={row['Comparator_positive_percent']:.2f}%"
                )
            lines.append("")
    path = OUTPUT_DIR / "Figure4_DKT_report.txt"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    logger.info("Report: %s", path)


def main():
    logger = setup_logger()
    logger.info("Starting Figure 4 common-DKT regional identification")
    errors = []
    rows = []
    try:
        labels, names, dkt_models = load_common_dkt()
        logger.info("Loaded common DKT: %s", DKT_PATH)
    except (OSError, ValueError, FileNotFoundError) as exc:
        logger.error("Common DKT: %s", exc)
        write_csv(
            OUTPUT_DIR / "Figure4_DKT_errors.csv",
            ERROR_COLUMNS,
            [{"Cohort": "", "Condition": "", "Error": str(exc)}],
        )
        return 1
    for cohort in COHORTS:
        require_complete(FREQUENCY_DIR, cohort, COHORTS[cohort], CONDITIONS[cohort])
        for condition in CONDITIONS[cohort]:
            try:
                frequency = load_frequency(cohort, condition, dkt_models)
                group_rows = compute_rows(cohort, condition, frequency, labels, names)
                rows.extend(group_rows)
                logger.info(
                    "%s / %s: %d DKT regions", cohort, condition, len(group_rows)
                )
            except (OSError, ValueError, FileNotFoundError) as exc:
                logger.error("%s / %s: %s", cohort, condition, exc)
                errors.append(
                    {"Cohort": cohort, "Condition": condition, "Error": str(exc)}
                )
    comparisons = compare_rows(rows)
    write_csv(OUTPUT_DIR / "Figure4_DKT_summary.csv", SUMMARY_COLUMNS, rows)
    write_csv(
        OUTPUT_DIR / "Figure4_DKT_FastSurfer_vs_Log_comparison.csv",
        COMPARISON_COLUMNS,
        comparisons,
    )
    write_csv(OUTPUT_DIR / "Figure4_DKT_errors.csv", ERROR_COLUMNS, errors)
    write_report(rows, comparisons, logger)
    logger.info(
        "Completed: %d regional rows; %d comparisons; %d errors",
        len(rows),
        len(comparisons),
        len(errors),
    )
    if errors:
        logger.warning("Incomplete results: review Figure4_DKT_errors.csv")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
