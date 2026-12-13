#!/usr/bin/env python3
"""Compute within-region vertex correlations using a common DKT atlas in fsLR32k space."""

from pathlib import Path
import csv
import logging
import json
import hashlib
from datetime import datetime, timezone
import numpy as np
import nibabel as nib

DKT_PATH = Path("/home/monster/DKT40JT/fsaverage.aparc.DKT40JT.32k_fs_LR.dlabel.nii")
MEASURES = ("thickness_s4", "MyelinMap_BC_s4")
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from subject_ids import load_subjects

COHORTS = {
    "C1": (
        "Cohort1",
        load_subjects("C1"),
        ("FS6", "FastSurfer", "LogStrip", "LogHybrid"),
    ),
    "C2": (
        "Cohort2",
        load_subjects("C2"),
        ("FastSurfer", "LogStrip", "LogHybrid"),
    ),
}
HEMIS = ("CIFTI_STRUCTURE_CORTEX_LEFT", "CIFTI_STRUCTURE_CORTEX_RIGHT")
N_VERTICES = 32492

DKT_ROIS = (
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
)
MIN_VERTICES = 3


def cifti_path(condition, subject, measure):
    return (
        ROOT
        / condition
        / subject
        / "MNINonLinear"
        / "fsaverage_LR32k"
        / f"{subject}.{measure}.32k_fs_LR.dscalar.nii"
    )


def cortex_array(data, axis):
    """Align by hemisphere and surface vertex ID, never by array position."""
    full = np.full(2 * N_VERTICES, np.nan, dtype=float)
    seen = set()
    for structure, slc, model in axis.iter_structures():
        if structure not in HEMIS:
            continue
        if structure in seen:
            raise ValueError(f"Duplicate cortical structure: {structure}")
        seen.add(structure)
        if int(model.nvertices[structure]) != N_VERTICES:
            raise ValueError(f"Expected fsLR32k surface: {structure}")
        vertices = np.asarray(model.vertex, dtype=int)
        if (
            np.any(vertices < 0)
            or np.any(vertices >= N_VERTICES)
            or len(np.unique(vertices)) != len(vertices)
        ):
            raise ValueError(f"Invalid or duplicate vertex IDs: {structure}")
        offset = HEMIS.index(structure) * N_VERTICES
        full[offset + vertices] = data[slc]
    if seen != set(HEMIS):
        raise ValueError("Both cortical hemispheres are required")
    return full


def load_image(path, label=False):
    img = nib.load(str(path))
    if not isinstance(img, nib.Cifti2Image) or img.ndim != 2 or img.shape[0] != 1:
        raise ValueError(f"Expected a single-map CIFTI: {path}")
    expected = (
        nib.cifti2.cifti2_axes.LabelAxis if label else nib.cifti2.cifti2_axes.ScalarAxis
    )
    if not isinstance(img.header.get_axis(0), expected):
        raise ValueError(f"Unexpected CIFTI map type: {path}")
    return img


def load_map(path):
    img = load_image(path)
    return cortex_array(np.asarray(img.dataobj)[0], img.header.get_axis(1))


def load_common_rois():
    img = load_image(DKT_PATH, label=True)
    labels = cortex_array(np.asarray(img.dataobj)[0], img.header.get_axis(1))
    finite = np.isfinite(labels)
    if np.any(labels[finite] != np.floor(labels[finite])):
        raise ValueError("Non-integer atlas label values")
    table = img.header.get_axis(0).label[0]
    names = {int(k): str(v[0]).strip() for k, v in table.items()}
    rois = {}
    for index, hemi in enumerate(("L", "R")):
        hemi_mask = np.zeros(len(labels), dtype=bool)
        hemi_mask[index * N_VERTICES : (index + 1) * N_VERTICES] = True
        for roi in DKT_ROIS:
            keys = [key for key, name in names.items() if name == f"{hemi}_{roi}"]
            if len(keys) != 1:
                raise ValueError(f"Expected exactly one common DKT label: {hemi}_{roi}")
            mask = hemi_mask & finite & (labels == keys[0])
            if not mask.any():
                raise ValueError(f"Empty common DKT ROI: {hemi}_{roi}")
            rois[(hemi, roi)] = mask
    return rois


def pearson(x, y):
    x = x - x.mean()
    y = y - y.mean()
    denominator = np.sqrt(np.dot(x, x) * np.dot(y, y))
    return float(np.dot(x, y) / denominator) if denominator > 0 else np.nan


def fisher_mean(rs):
    arr = np.asarray(rs, dtype=float)
    arr = arr[np.isfinite(arr)]
    if not len(arr):
        return np.nan
    return float(np.tanh(np.mean(np.arctanh(np.clip(arr, -1 + 1e-12, 1 - 1e-12)))))


def write_csv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def check_inputs():
    required = [DKT_PATH]
    required += [
        cifti_path(condition, subject, measure)
        for subject in SUBJECTS
        for condition in CONDITIONS
        for measure in MEASURES
    ]
    missing = [path for path in required if not path.is_file()]
    if missing:
        preview = "\n".join(str(path) for path in missing[:5])
        raise FileNotFoundError(
            f"{len(missing)} required inputs missing. No results written.\n{preview}"
        )


def main(cohort):
    global ROOT, SUBJECTS, CONDITIONS, PAIRS, OUTPUT_DIR
    folder, SUBJECTS, CONDITIONS = COHORTS[cohort]
    ROOT = Path("/mnt/data") / folder
    PAIRS = [
        ("LogStrip", "LogHybrid"),
        ("FastSurfer", "LogStrip"),
        ("FastSurfer", "LogHybrid"),
    ]
    if cohort == "C1":
        PAIRS += [("FS6", "FastSurfer"), ("FS6", "LogStrip"), ("FS6", "LogHybrid")]
    OUTPUT_DIR = Path(__file__).resolve().parent / "results_common_DKT40JT" / cohort
    check_inputs()
    rois = load_common_rois()
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        filename=OUTPUT_DIR / "run.log",
        filemode="w",
        level=logging.INFO,
        format="%(levelname)s %(message)s",
        force=True,
    )
    individual = []
    failures = []
    metadata = {
        "status": "running",
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "cohort": cohort,
        "subjects": SUBJECTS,
        "conditions": CONDITIONS,
        "pairs": PAIRS,
        "measures": MEASURES,
        "atlas": str(DKT_PATH),
        "atlas_sha256": hashlib.sha256(DKT_PATH.read_bytes()).hexdigest(),
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "data_root": str(ROOT),
        "smoothing": "4 mm FWHM; precomputed _s4 inputs",
        "validity": "pairwise finite positive values, intersected with fixed atlas ROI",
        "aggregation": "within-subject ROI Pearson r; Fisher-z mean across subjects per ROI",
        "inputs": [
            str(cifti_path(c, sub, m))
            for sub in SUBJECTS
            for c in CONDITIONS
            for m in MEASURES
        ],
    }
    manifest = OUTPUT_DIR / "run_metadata.json"
    manifest.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    for subject in SUBJECTS:
        for measure in MEASURES:
            maps = {}
            for condition in CONDITIONS:
                try:
                    maps[condition] = load_map(cifti_path(condition, subject, measure))
                except Exception as exc:
                    failures.append(
                        {
                            "Subject": subject,
                            "Measure": f"{measure}/{condition}",
                            "Issue": str(exc),
                        }
                    )
                    logging.error("%s %s %s: %s", subject, measure, condition, exc)

            for first, second in PAIRS:
                if first not in maps or second not in maps:
                    continue
                x, y = maps[first], maps[second]
                valid = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
                for (hemi, roi), roi_mask in rois.items():
                    keep = valid & roi_mask
                    n = int(keep.sum())
                    r = pearson(x[keep], y[keep]) if n >= MIN_VERTICES else np.nan
                    individual.append(
                        {
                            "Measure": measure,
                            "First": first,
                            "Second": second,
                            "Subject": subject,
                            "Hemisphere": hemi,
                            "ROI": roi,
                            "ROI_vertices": int(roi_mask.sum()),
                            "Valid_vertices": n,
                            "Pearson_r": r,
                        }
                    )
        print(f"Processed {subject}", flush=True)

    write_csv(
        OUTPUT_DIR / f"{cohort}_DKT_vertex_subjectwise.csv",
        individual,
        [
            "Measure",
            "First",
            "Second",
            "Subject",
            "Hemisphere",
            "ROI",
            "ROI_vertices",
            "Valid_vertices",
            "Pearson_r",
        ],
    )

    roi_summary = []
    for measure in MEASURES:
        for first, second in PAIRS:
            for hemi in ("L", "R"):
                for roi in DKT_ROIS:
                    group = [
                        row
                        for row in individual
                        if (
                            row["Measure"],
                            row["First"],
                            row["Second"],
                            row["Hemisphere"],
                            row["ROI"],
                        )
                        == (measure, first, second, hemi, roi)
                    ]
                    rs = np.array([row["Pearson_r"] for row in group], dtype=float)
                    rs = rs[np.isfinite(rs)]
                    roi_summary.append(
                        {
                            "Measure": measure,
                            "First": first,
                            "Second": second,
                            "Hemisphere": hemi,
                            "ROI": roi,
                            "N_subjects": len(rs),
                            "Fisher_mean_r": fisher_mean(rs),
                            "Median_subject_r": (
                                float(np.median(rs)) if len(rs) else np.nan
                            ),
                            "Min_subject_r": float(np.min(rs)) if len(rs) else np.nan,
                            "Max_subject_r": float(np.max(rs)) if len(rs) else np.nan,
                        }
                    )
    write_csv(
        OUTPUT_DIR / f"{cohort}_DKT_vertex_62ROI.csv",
        roi_summary,
        [
            "Measure",
            "First",
            "Second",
            "Hemisphere",
            "ROI",
            "N_subjects",
            "Fisher_mean_r",
            "Median_subject_r",
            "Min_subject_r",
            "Max_subject_r",
        ],
    )

    summary = []
    for measure in MEASURES:
        for first, second in PAIRS:
            group = [
                row
                for row in roi_summary
                if (row["Measure"], row["First"], row["Second"])
                == (measure, first, second)
            ]
            rs = np.array([row["Fisher_mean_r"] for row in group], dtype=float)
            rs = rs[np.isfinite(rs)]
            z = np.arctanh(np.clip(rs, -1 + 1e-12, 1 - 1e-12))
            summary.append(
                {
                    "Measure": measure,
                    "First": first,
                    "Second": second,
                    "N_ROIs": len(rs),
                    "Fisher_mean_across_ROIs_r": (
                        float(np.tanh(z.mean())) if len(z) else np.nan
                    ),
                    "Median_ROI_r": float(np.median(rs)) if len(rs) else np.nan,
                    "ROI_IQR_Q1": float(np.percentile(rs, 25)) if len(rs) else np.nan,
                    "ROI_IQR_Q3": float(np.percentile(rs, 75)) if len(rs) else np.nan,
                    "Min_ROI_r": float(np.min(rs)) if len(rs) else np.nan,
                    "Max_ROI_r": float(np.max(rs)) if len(rs) else np.nan,
                }
            )
    write_csv(
        OUTPUT_DIR / f"{cohort}_DKT_vertex_summary.csv",
        summary,
        [
            "Measure",
            "First",
            "Second",
            "N_ROIs",
            "Fisher_mean_across_ROIs_r",
            "Median_ROI_r",
            "ROI_IQR_Q1",
            "ROI_IQR_Q3",
            "Min_ROI_r",
            "Max_ROI_r",
        ],
    )
    write_csv(
        OUTPUT_DIR / f"{cohort}_DKT_vertex_errors.csv",
        failures,
        ["Subject", "Measure", "Issue"],
    )
    invalid = sum(not np.isfinite(row["Pearson_r"]) for row in individual)
    expected = len(SUBJECTS) * len(PAIRS) * len(MEASURES) * len(rois)
    complete = not failures and not invalid and len(individual) == expected
    metadata.update(
        status="complete" if complete else "incomplete",
        finished_utc=datetime.now(timezone.utc).isoformat(),
        expected_rows=expected,
        result_rows=len(individual),
        input_issues=len(failures),
        invalid_correlations=invalid,
    )
    manifest.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(
        f"{metadata['status'].upper()}: {len(individual)}/{expected} subject-ROI results; "
        f"{len(failures)} input issues; {invalid} invalid correlations"
    )
    if not complete:
        raise RuntimeError(
            "Incomplete analysis; inspect errors CSV and run_metadata.json"
        )
    print(f"Output: {OUTPUT_DIR.resolve()}")
