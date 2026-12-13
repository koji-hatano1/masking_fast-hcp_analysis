"""Validate participant, hemisphere and condition coverage before aggregation."""

from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from subject_ids import load_subjects

SUBJECTS = {
    "Cohort1": load_subjects("C1"),
    "Cohort2": load_subjects("C2"),
}


def check_numeric(frame, columns, path, positive=False):
    values = frame[columns].apply(pd.to_numeric, errors="raise").to_numpy(float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(f"Nonfinite or negative metrics: {path}")
    if positive and (values <= 0).any():
        raise ValueError(f"Expected positive metrics: {path}")


def validate_inputs(directory, cohort, methods, runtime=False):
    directory = Path(directory)
    subjects = SUBJECTS[cohort]
    path = directory / f"master_dataset_{cohort}.csv"
    frame = pd.read_csv(path, dtype={"Subj": str})
    frame = frame[frame.Condition.isin(methods)].copy()
    keys = ["Subj", "Condition", "Hemi"]
    actual = set(frame[keys].itertuples(index=False, name=None))
    expected = set(product(subjects, methods, ["L", "R"]))
    if frame.duplicated(keys).any() or actual != expected:
        raise ValueError(
            f"Incomplete/duplicate coverage: {path}; "
            f"missing={sorted(expected-actual)}; extra={sorted(actual-expected)}"
        )
    check_numeric(frame, ["Thick_Mean", "MyelinBC_Mean"], path, positive=True)
    check_numeric(frame, ["Thick_SD", "MyelinBC_SD"], path)
    pairs = [("FastSurfer", c) for c in methods if c != "FastSurfer"]
    pairs.append(("LogHybrid", "LogStrip"))
    for a, b in pairs:
        candidates = [
            directory / f"comparison_{cohort}_{a}_vs_{b}.csv",
            directory / f"comparison_{cohort}_{b}_vs_{a}.csv",
        ]
        path = next((p for p in candidates if p.is_file()), None)
        if path is None:
            raise FileNotFoundError(f"Missing geometry comparison: {candidates}")
        frame = pd.read_csv(path, dtype={"Subj": str})
        if frame.Subj.duplicated().any() or set(frame.Subj) != set(subjects):
            raise ValueError(f"Incomplete/duplicate subjects: {path}")
        check_numeric(
            frame,
            [
                "Dice_L",
                "Dice_R",
                "Dist_L_Pial",
                "Dist_R_Pial",
                "Dist_L_White",
                "Dist_R_White",
            ],
            path,
        )
        if (frame[["Dice_L", "Dice_R"]].to_numpy(float) > 1).any():
            raise ValueError(f"Dice outside [0, 1]: {path}")
    if runtime:
        path = directory / "runtime_summary.csv"
        frame = pd.read_csv(path)
        frame = frame[frame.Condition.isin(methods)]
        if frame.Condition.duplicated().any() or set(frame.Condition) != set(methods):
            raise ValueError(f"Missing/duplicate runtime conditions: {path}")
        check_numeric(frame, ["Total_sec", "FS_sec"], path, positive=True)
    return True
