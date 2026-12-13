#!/usr/bin/env python3
"""Select Cohort 2 and independently resample HCP S1200 T1w/T2w to 1 mm.

Requires pandas and MRtrix3 (mrgrid). The metadata CSV must already be
restricted to the HCP S1200 100 Unrelated Subjects cohort. No T1w–T2w
rigid registration or common-grid enforcement is performed.
"""

import os
import shutil
import subprocess
import sys
import tempfile
import zipfile
from datetime import datetime
from pathlib import Path

import pandas as pd

# Configure the metadata CSV, source ZIP directory, and output root here.
# INPUT_CSV is the original HCP metadata (not the selected 20-subject CSV).
# The source ZIP naming convention must match the downloaded HCP files.
BASE_DIR = Path("/mnt/research/u20")
INPUT_CSV = "HCP_YA_subjects_2026_09_24_15_36_25.csv"
ZIP_DIR = Path("/media/sf_OpenDATA/HCP")
ZIP_NAME_TEMPLATE = "{subject}_3T_Structural_unproc.zip"
OUTPUT_DIR = Path("/mnt/research/HU20")
RANDOM_STATE = 42
N_PER_SEX = 10


class Logger:
    def __init__(self, filename):
        self.terminal = sys.stdout
        self.log = open(filename, "w", encoding="utf-8")

    def write(self, message):
        self.terminal.write(message)
        self.log.write(message)

    def flush(self):
        self.terminal.flush()
        self.log.flush()

    def close(self):
        self.log.close()


def select_subjects():
    csv_path = BASE_DIR / INPUT_CSV
    if not csv_path.is_file():
        csv_path = Path(INPUT_CSV)
    print(f"[INFO] Metadata: {csv_path}", flush=True)
    print(
        "[INFO] Input must be the pre-defined 100 Unrelated Subjects CSV.", flush=True
    )
    df = pd.read_csv(csv_path)
    df.columns = df.columns.str.strip()
    required = ["Subject", "3T_Full_MR_Compl", "QC_Issue", "Gender", "Age"]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns: {missing}")

    completed = df["3T_Full_MR_Compl"].astype(str).str.upper().str.strip() == "TRUE"
    no_qc = df["QC_Issue"].isna() | (df["QC_Issue"].astype(str).str.strip() == "")
    eligible = df[completed & no_qc]
    male = eligible[eligible["Gender"].str.strip().str.upper() == "M"]
    female = eligible[eligible["Gender"].str.strip().str.upper() == "F"]
    if len(male) < N_PER_SEX or len(female) < N_PER_SEX:
        raise ValueError("Fewer than 10 eligible subjects in a sex-specific pool.")

    selected = (
        pd.concat(
            [
                male.sample(n=N_PER_SEX, random_state=RANDOM_STATE),
                female.sample(n=N_PER_SEX, random_state=RANDOM_STATE),
            ]
        )
        .sort_values(by="Subject", ascending=True)
        .reset_index(drop=True)
    )
    age_map = {"22-25": 23.5, "26-30": 28.0, "31-35": 33.0, "36+": 36.0}
    selected["Age_Clean"] = selected["Age"].astype(str).str.strip()
    selected["Age_Numeric"] = selected["Age_Clean"].map(age_map)
    subjects = [str(s).strip() for s in selected["Subject"].tolist()]
    print(f"[INFO] Selected subjects ({len(subjects)}): {subjects}", flush=True)
    print("[INFO] Sex distribution:\n" + selected["Gender"].value_counts().to_string())
    print("[INFO] Age bins:\n" + selected["Age"].value_counts().to_string())
    print(
        f"[INFO] Approximate age mean ± SD: {selected['Age_Numeric'].mean():.2f} ± {selected['Age_Numeric'].std():.2f}"
    )
    print("[INFO] Age statistics use bin representatives, not actual ages.")

    with (BASE_DIR / "subjects_sorted.txt").open("w", encoding="utf-8") as f:
        for subject in subjects:
            f.write(subject + "\n")
    selected.to_csv(BASE_DIR / "Cohort_2_unrelated_20.csv", index=False)
    return subjects


def find_member(archive, subject, modality):
    # HCP unprocessed structural archives conventionally contain T1w_MPR1
    # and T2w_SPC1 NIfTI files. Require an unambiguous match.
    suffix = f"{subject}_3T_{modality}.nii.gz"
    candidates = [
        n for n in archive.namelist() if not n.endswith("/") and Path(n).name == suffix
    ]
    if len(candidates) != 1:
        raise ValueError(f"Expected one {suffix} in ZIP; found {len(candidates)}")
    return candidates[0]


def resample_subject(subject):
    zip_path = ZIP_DIR / ZIP_NAME_TEMPLATE.format(subject=subject)
    if not zip_path.is_file():
        raise FileNotFoundError(f"Missing ZIP: {zip_path}")
    raw_dir = OUTPUT_DIR / subject / "RawData"
    raw_dir.mkdir(parents=True, exist_ok=True)

    with zipfile.ZipFile(zip_path) as archive:
        for modality, output_name in (
            ("T1w_MPR1", f"{subject}_T1w_MPR.nii.gz"),
            ("T2w_SPC1", f"{subject}_T2w_SPC.nii.gz"),
        ):
            output_path = raw_dir / output_name
            if output_path.is_file() and output_path.stat().st_size > 0:
                print(f"[SKIP] Existing output: {output_path}", flush=True)
                continue
            member = find_member(archive, subject, modality)
            with tempfile.TemporaryDirectory(prefix=f"hcp_{subject}_") as tmp:
                input_path = Path(tmp) / Path(member).name
                with archive.open(member) as source, input_path.open("wb") as dest:
                    shutil.copyfileobj(source, dest)
                # Independent voxel-size regridding only: no registration.
                command = [
                    "mrgrid",
                    str(input_path),
                    "regrid",
                    str(output_path),
                    "-voxel",
                    "1.0",
                    "-force",
                ]
                print("[RUN] " + " ".join(command), flush=True)
                subprocess.run(command, check=True)
                if not output_path.is_file() or output_path.stat().st_size == 0:
                    raise RuntimeError(f"Output missing or empty: {output_path}")
                print(f"[OK] {output_path}", flush=True)


def main():
    (BASE_DIR / "logs").mkdir(parents=True, exist_ok=True)
    log_path = (
        BASE_DIR / "logs" / f"selection_and_regrid_{datetime.now():%Y%m%d_%H%M%S}.log"
    )
    logger = Logger(log_path)
    original_stdout = sys.stdout
    sys.stdout = logger
    try:
        print(f"[INFO] Started: {datetime.now():%Y-%m-%d %H:%M:%S}", flush=True)
        subjects = select_subjects()
        for subject in subjects:
            print(f"\n[SUBJECT] {subject}", flush=True)
            resample_subject(subject)
        print(f"\n[SUCCESS] All subjects processed. Log: {log_path}", flush=True)
        return 0
    except Exception as exc:
        print(f"[ERROR] {type(exc).__name__}: {exc}", flush=True)
        return 1
    finally:
        sys.stdout = original_stdout
        logger.close()


if __name__ == "__main__":
    sys.exit(main())
