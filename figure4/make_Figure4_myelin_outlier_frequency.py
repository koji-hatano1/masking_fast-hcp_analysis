#!/usr/bin/env python3
"""Generate individual outlier masks and group frequencies from unsmoothed MyelinMap_BC."""

from pathlib import Path
import csv
import json
import hashlib
from datetime import datetime, timezone
import numpy as np
import nibabel as nib
from nibabel.cifti2.cifti2_axes import ScalarAxis

ROOT = Path("/mnt/data")
OUT = Path(__file__).resolve().parent / "WholeCortex_Outliers_ConditionSpecific"
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from subject_ids import load_subjects

COHORTS = {
    "C1": {
        "folder": "Cohort1",
        "subjects": load_subjects("C1"),
        "conditions": ("FS6", "FastSurfer", "LogStrip", "LogHybrid"),
    },
    "C2": {
        "folder": "Cohort2",
        "subjects": load_subjects("C2"),
        "conditions": ("FastSurfer", "LogStrip", "LogHybrid"),
    },
}
MEASURES = ("MyelinMap_BC",)
ROBUST_Z_CUTOFF = 5.0
MAD_SCALE = 1.4826


def input_path(cfg, subject, condition, measure):
    return (
        ROOT
        / cfg["folder"]
        / condition
        / subject
        / "MNINonLinear"
        / "fsaverage_LR32k"
        / f"{subject}.{measure}.32k_fs_LR.dscalar.nii"
    )


def load(path):
    img = nib.load(str(path))
    if not isinstance(img, nib.Cifti2Image):
        raise ValueError(f"Not a CIFTI: {path}")
    data = np.asarray(img.dataobj)
    if data.ndim != 2 or data.shape[0] != 1:
        raise ValueError(f"Expected one scalar map: {path}")
    return np.asarray(data[0], dtype=float), img.header.get_axis(1)


def cortical_indices(axis):
    lookup = {}
    for structure, slc, model in axis.iter_structures():
        hemi = {
            "CIFTI_STRUCTURE_CORTEX_LEFT": "L",
            "CIFTI_STRUCTURE_CORTEX_RIGHT": "R",
        }.get(structure)
        if hemi:
            if int(model.nvertices[structure]) != 32492:
                raise ValueError(f"Expected fsLR32k: {structure}")
            if np.any(model.vertex < 0) or np.any(model.vertex >= 32492):
                raise ValueError(f"Invalid surface vertex ID: {structure}")
            for offset, vertex in enumerate(model.vertex):
                key = (hemi, int(vertex))
                if key in lookup:
                    raise ValueError(f"Duplicate vertex: {key}")
                lookup[key] = slc.start + offset
    if {key[0] for key in lookup} != {"L", "R"}:
        raise ValueError("Both cortical hemispheres are required")
    return lookup


def save_cifti(path, array, axis, names):
    header = nib.cifti2.Cifti2Header.from_axes((ScalarAxis(names), axis))
    nib.save(
        nib.Cifti2Image(np.asarray(array, dtype=np.float32), header=header), str(path)
    )


def write_csv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8-sig") as file:
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def run(cohort, cfg, measure):
    out = OUT / cohort / measure
    out.mkdir(parents=True, exist_ok=True)
    metadata_path = out / "run_metadata.json"
    metadata = dict(
        status="running",
        cohort=cohort,
        measure=measure,
        subjects=cfg["subjects"],
        conditions=cfg["conditions"],
        expected_subjects=len(cfg["subjects"]),
        started_utc=datetime.now(timezone.utc).isoformat(),
        code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        threshold="median + 5 * 1.4826 * MAD; own finite positive cortex",
        denominator="all planned subjects; not available-case vertex count",
        input_files=[
            str(input_path(cfg, s, c, measure))
            for s in cfg["subjects"]
            for c in cfg["conditions"]
        ],
    )
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    summary, vertices, errors = [], [], []
    counts = None
    group_axis = None
    group_lookup = None
    successful = []
    for subject in cfg["subjects"]:
        try:
            loaded = {
                condition: load(input_path(cfg, subject, condition, measure))
                for condition in cfg["conditions"]
            }
            local = {}
            for condition, (data, axis) in loaded.items():
                lookup = cortical_indices(axis)
                cortex = np.zeros(len(axis), dtype=bool)
                cortex[list(lookup.values())] = True
                valid = cortex & np.isfinite(data) & (data > 0)
                x = data[valid]
                if len(x) < 100:
                    raise ValueError(
                        f"{subject} {condition}: too few valid cortical vertices"
                    )
                median = float(np.median(x))
                mad = float(np.median(np.abs(x - median)))
                scale = MAD_SCALE * mad
                if scale <= 0:
                    raise ValueError(f"{subject} {condition}: zero MAD")
                threshold = median + ROBUST_Z_CUTOFF * scale
                high = valid & (data > threshold)
                local[condition] = (
                    axis,
                    lookup,
                    high,
                    valid,
                    median,
                    mad,
                    threshold,
                    data,
                )
            if group_axis is None:
                group_axis = loaded[cfg["conditions"][0]][1]
                group_lookup = cortical_indices(group_axis)
                counts = {
                    c: np.zeros(len(group_axis), dtype=np.float32)
                    for c in cfg["conditions"]
                }
            if any(set(info[1]) != set(group_lookup) for info in local.values()):
                raise ValueError(
                    f"{subject}: cortical surface vertex sets do not match group axis"
                )
            # Commit a subject only after all conditions passed validation.
            for condition, (
                axis,
                lookup,
                high,
                valid,
                median,
                mad,
                threshold,
                data,
            ) in local.items():
                mask = np.zeros(len(axis), dtype=np.float32)
                mask[high] = 1
                for (hemi, vertex), index in lookup.items():
                    if high[index]:
                        counts[condition][group_lookup[(hemi, vertex)]] += 1
                        vertices.append(
                            {
                                "Cohort": cohort,
                                "Measure": measure,
                                "Subject": subject,
                                "Condition": condition,
                                "Hemisphere": hemi,
                                "Surface_vertex": vertex,
                                "Value": float(data[index]),
                                "Own_threshold": threshold,
                            }
                        )
                summary.append(
                    {
                        "Cohort": cohort,
                        "Measure": measure,
                        "Subject": subject,
                        "Condition": condition,
                        "Median": median,
                        "MAD": mad,
                        "Own_threshold": threshold,
                        "Valid_vertices": int(valid.sum()),
                        "Outlier_vertices": int(high.sum()),
                        "Outlier_fraction": float(high.sum() / valid.sum()),
                        "Maximum": float(data[valid].max()),
                    }
                )
                save_cifti(
                    out / f"{subject}.{condition}.outlier_mask.32k_fs_LR.dscalar.nii",
                    mask[np.newaxis, :],
                    axis,
                    ["Outlier_binary"],
                )
            successful.append(subject)
            print(f"{cohort} {measure}: {subject} OK", flush=True)
        except Exception as exc:
            errors.append({"Subject": subject, "Issue": str(exc)})
            print(f"{cohort} {measure}: {subject} FAILED: {exc}", flush=True)
    write_csv(
        out / "outlier_summary.csv",
        summary,
        [
            "Cohort",
            "Measure",
            "Subject",
            "Condition",
            "Median",
            "MAD",
            "Own_threshold",
            "Valid_vertices",
            "Outlier_vertices",
            "Outlier_fraction",
            "Maximum",
        ],
    )
    write_csv(
        out / "outlier_vertices.csv",
        vertices,
        [
            "Cohort",
            "Measure",
            "Subject",
            "Condition",
            "Hemisphere",
            "Surface_vertex",
            "Value",
            "Own_threshold",
        ],
    )
    write_csv(out / "errors.csv", errors, ["Subject", "Issue"])
    if errors or successful != cfg["subjects"]:
        metadata.update(status="failed", successful_subjects=successful, errors=errors)
        metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
        raise RuntimeError(
            f'{cohort}: incomplete cohort; see {out / "errors.csv"}. '
            "No new group frequencies generated; old outputs are not valid for this run."
        )
    if successful:
        for condition in cfg["conditions"]:
            save_cifti(
                out
                / f"{condition}.outlier_frequency_n{len(successful)}.32k_fs_LR.dscalar.nii",
                np.stack(
                    (counts[condition], 100 * counts[condition] / len(successful))
                ),
                group_axis,
                ["N_subjects_outlier", "Percent_subjects_outlier"],
            )
    metadata.update(
        status="complete",
        successful_subjects=successful,
        completed_utc=datetime.now(timezone.utc).isoformat(),
    )
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(
        f'{cohort} {measure}: {len(successful)}/{len(cfg["subjects"])} complete; output {out}'
    )


def main():
    for cohort, cfg in COHORTS.items():
        for measure in MEASURES:
            run(cohort, cfg, measure)


if __name__ == "__main__":
    main()
