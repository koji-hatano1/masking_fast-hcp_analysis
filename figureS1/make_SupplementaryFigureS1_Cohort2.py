#!/usr/bin/env python3
# Generate Supplementary Figure S1 mask differences in MNI space.
# Resample each binary mask before computing directional differences.
# Average the binary differences across participants to obtain voxel-wise proportions.

from pathlib import Path
import shutil
import subprocess

import numpy as np
import nibabel as nib

# ==========================================================================================
# USER SETTINGS
# ==========================================================================================

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from subject_ids import load_subjects

SUBJECTS = load_subjects("C2")


# ------------------------------------------------------------------------------------------
# Force regeneration
#
# 0 = reuse existing subject-level outputs when all required outputs are available
# 1 = regenerate subject-level outputs
#
# Group proportion maps are always regenerated from the available subject-level
# directional difference maps.
# ------------------------------------------------------------------------------------------

REBUILD = 1


# ==========================================================================================
# PATHS
# ==========================================================================================

COHORT_ROOT = Path("/mnt/data/Cohort2")


LOGSTRIP_ROOT = COHORT_ROOT / "LogStrip"


LOGHYBRID_ROOT = COHORT_ROOT / "LogHybrid"


BASE = Path.cwd()


OUT_DIR = BASE / "MaskRelationships_Cohort2"


SUBJECT_OUT = OUT_DIR / "subjects"


OUT_DIR.mkdir(
    parents=True,
    exist_ok=True,
)


SUBJECT_OUT.mkdir(
    parents=True,
    exist_ok=True,
)


# ==========================================================================================
# GROUP OUTPUT FILES
# ==========================================================================================

GROUP_FILES = {
    "C1_T1": (OUT_DIR / "C1_T1w_only_proportion.nii.gz"),
    "C1_T2": (OUT_DIR / "C1_T2w_only_proportion.nii.gz"),
    "C2_REMOVED": (OUT_DIR / "C2_T2w_removed_by_threshold_proportion.nii.gz"),
    "C3_HYBRID": (OUT_DIR / "C3_Hybrid_only_proportion.nii.gz"),
    "C3_STRIP": (OUT_DIR / "C3_Strip_only_proportion.nii.gz"),
}


# ==========================================================================================
# EXTERNAL COMMANDS
# ==========================================================================================


def check_command(command):
    """Check whether an external command is available."""

    if shutil.which(command) is None:

        raise RuntimeError(f"Required command not found: {command}")


def run_command(command):
    """Run an external command and stop on failure."""

    print(" ".join(str(x) for x in command))

    subprocess.run(
        command,
        check=True,
    )


# ==========================================================================================
# BASIC NIFTI FUNCTIONS
# ==========================================================================================


def load_nifti(path):
    """Load a NIfTI image and floating-point data."""

    if not path.exists():

        raise FileNotFoundError(f"Missing NIfTI file:\n{path}")

    img = nib.load(str(path))

    data = img.get_fdata()

    return img, data


def save_binary_like(
    reference_img,
    binary_data,
    output_file,
):
    """Save binary data using the geometry of a reference image."""

    header = reference_img.header.copy()

    header.set_data_dtype(np.uint8)

    out_img = nib.Nifti1Image(
        binary_data.astype(np.uint8),
        reference_img.affine,
        header,
    )

    nib.save(
        out_img,
        str(output_file),
    )


# ==========================================================================================
# SUBJECT-LEVEL PROCESSING
# ==========================================================================================


def process_subject(subject):
    """
    Generate the five subject-level directional difference maps.

    Source masks are first binarized and transformed independently to MNI space.
    Directional differences are then calculated on the transformed binary masks.
    """

    print("")
    print("============================================================")
    print(f"Subject: {subject}")
    print("============================================================")

    # --------------------------------------------------------------------------------------
    # Source directories
    # --------------------------------------------------------------------------------------

    hybrid_mask_dir = LOGHYBRID_ROOT / subject / "T1w" / "MaskAnalysis"

    strip_mask_dir = LOGSTRIP_ROOT / subject / "T1w" / "MaskAnalysis"

    mni_dir = LOGHYBRID_ROOT / subject / "MNINonLinear"

    # --------------------------------------------------------------------------------------
    # Source masks
    # --------------------------------------------------------------------------------------

    t1_mask = hybrid_mask_dir / "T1w_tmp_mask.nii.gz"

    t2_mask = hybrid_mask_dir / "T2w_tmp_mask.nii.gz"

    t2_thr_mask = hybrid_mask_dir / "T2w_tmp_thr_mask.nii.gz"

    strip_mask = strip_mask_dir / "t2log-strip_mask.nii.gz"

    hybrid_mask = hybrid_mask_dir / "t2log-hybrid_mask.nii.gz"

    # --------------------------------------------------------------------------------------
    # MNI transformation
    # --------------------------------------------------------------------------------------

    warp = mni_dir / "xfms" / "acpc_dc2standard.nii.gz"

    reference = mni_dir / "T1w_restore.nii.gz"

    required = [
        t1_mask,
        t2_mask,
        t2_thr_mask,
        strip_mask,
        hybrid_mask,
        warp,
        reference,
    ]

    for path in required:

        if not path.exists():

            raise FileNotFoundError(f"Missing required input:\n{path}")

    # --------------------------------------------------------------------------------------
    # Output directory
    # --------------------------------------------------------------------------------------

    subject_out = SUBJECT_OUT / subject

    subject_out.mkdir(
        parents=True,
        exist_ok=True,
    )

    # --------------------------------------------------------------------------------------
    # Native binary files
    # --------------------------------------------------------------------------------------

    native_files = {
        "T1": (subject_out / "T1w_mask_native.nii.gz"),
        "T2": (subject_out / "T2w_mask_native.nii.gz"),
        "T2THR": (subject_out / "T2w_thresholded_mask_native.nii.gz"),
        "STRIP": (subject_out / "LogStrip_mask_native.nii.gz"),
        "HYBRID": (subject_out / "LogHybrid_mask_native.nii.gz"),
    }

    source_files = {
        "T1": t1_mask,
        "T2": t2_mask,
        "T2THR": t2_thr_mask,
        "STRIP": strip_mask,
        "HYBRID": hybrid_mask,
    }

    # --------------------------------------------------------------------------------------
    # MNI mask files
    # --------------------------------------------------------------------------------------

    mni_files = {
        "T1": (subject_out / "T1w_mask_MNI.nii.gz"),
        "T2": (subject_out / "T2w_mask_MNI.nii.gz"),
        "T2THR": (subject_out / "T2w_thresholded_mask_MNI.nii.gz"),
        "STRIP": (subject_out / "LogStrip_mask_MNI.nii.gz"),
        "HYBRID": (subject_out / "LogHybrid_mask_MNI.nii.gz"),
    }

    # --------------------------------------------------------------------------------------
    # Subject-level directional difference outputs
    # --------------------------------------------------------------------------------------

    diff_files = {
        "C1_T1": (subject_out / "C1_T1w_only_MNI.nii.gz"),
        "C1_T2": (subject_out / "C1_T2w_only_MNI.nii.gz"),
        "C2_REMOVED": (subject_out / "C2_T2w_removed_by_threshold_MNI.nii.gz"),
        "C3_HYBRID": (subject_out / "C3_Hybrid_only_MNI.nii.gz"),
        "C3_STRIP": (subject_out / "C3_Strip_only_MNI.nii.gz"),
    }

    # --------------------------------------------------------------------------------------
    # Reuse existing subject-level outputs when complete
    # --------------------------------------------------------------------------------------

    all_outputs = list(mni_files.values()) + list(diff_files.values())

    if REBUILD == 0 and all(path.exists() for path in all_outputs):

        print("Existing subject-level Cohort 2 outputs found; reusing.")

        return diff_files

    # --------------------------------------------------------------------------------------
    # Binarize and warp all source masks independently
    # --------------------------------------------------------------------------------------

    for key in [
        "T1",
        "T2",
        "T2THR",
        "STRIP",
        "HYBRID",
    ]:

        run_command(
            [
                "fslmaths",
                str(source_files[key]),
                "-bin",
                str(native_files[key]),
            ]
        )

        run_command(
            [
                "applywarp",
                "--rel",
                "--interp=nn",
                "-i",
                str(native_files[key]),
                "-r",
                str(reference),
                "-w",
                str(warp),
                "-o",
                str(mni_files[key]),
            ]
        )

        run_command(
            [
                "fslmaths",
                str(mni_files[key]),
                "-bin",
                str(mni_files[key]),
            ]
        )

    # --------------------------------------------------------------------------------------
    # Load transformed MNI masks
    # --------------------------------------------------------------------------------------

    binaries = {}

    reference_img = None

    reference_shape = None

    reference_affine = None

    for key in [
        "T1",
        "T2",
        "T2THR",
        "STRIP",
        "HYBRID",
    ]:

        img, data = load_nifti(mni_files[key])

        if reference_img is None:

            reference_img = img

            reference_shape = data.shape

            reference_affine = img.affine.copy()

        else:

            if data.shape != reference_shape:

                raise ValueError(f"{subject}: shape mismatch for {key}")

            if not np.allclose(
                img.affine,
                reference_affine,
                atol=1e-3,
            ):

                raise ValueError(f"{subject}: affine mismatch for {key}")

        binaries[key] = data > 0.5

    # --------------------------------------------------------------------------------------
    # C1: T1w vs T2w SynthStrip masks
    # --------------------------------------------------------------------------------------

    c1_t1 = binaries["T1"] & (~binaries["T2"])

    c1_t2 = binaries["T2"] & (~binaries["T1"])

    # --------------------------------------------------------------------------------------
    # C2: T2w SynthStrip voxels removed by log-threshold refinement
    # --------------------------------------------------------------------------------------

    c2_removed = binaries["T2"] & (~binaries["T2THR"])

    # --------------------------------------------------------------------------------------
    # C3: Final t2log-hybrid vs t2log-strip masks
    # --------------------------------------------------------------------------------------

    c3_hybrid = binaries["HYBRID"] & (~binaries["STRIP"])

    c3_strip = binaries["STRIP"] & (~binaries["HYBRID"])

    # --------------------------------------------------------------------------------------
    # Save subject-level directional difference masks
    # --------------------------------------------------------------------------------------

    output_arrays = {
        "C1_T1": c1_t1,
        "C1_T2": c1_t2,
        "C2_REMOVED": c2_removed,
        "C3_HYBRID": c3_hybrid,
        "C3_STRIP": c3_strip,
    }

    for key, array in output_arrays.items():

        save_binary_like(
            reference_img,
            array,
            diff_files[key],
        )

        print(f"{key}: " f"{int(np.count_nonzero(array))} voxels")

    return diff_files


# ==========================================================================================
# GROUP PROPORTION MAP
# ==========================================================================================


def create_group_map(
    key,
    subject_results,
):
    """
    Create a voxel-wise subject proportion map.

    Each subject-level directional difference map is binary.
    The group map is the voxel-wise mean across all subjects and therefore
    ranges from 0 to 1.

    No display threshold is applied here.
    """

    arrays = []

    reference_img = None

    reference_shape = None

    reference_affine = None

    print("")
    print("------------------------------------------------------------")
    print(f"Creating group proportion map: {key}")
    print("------------------------------------------------------------")

    for subject in SUBJECTS:

        path = subject_results[subject][key]

        if not path.exists():

            raise FileNotFoundError(f"Missing subject-level difference map:\n{path}")

        img = nib.load(str(path))

        data = img.get_fdata()

        if reference_img is None:

            reference_img = img

            reference_shape = data.shape

            reference_affine = img.affine.copy()

        else:

            if data.shape != reference_shape:

                raise ValueError(f"{key}: shape mismatch for subject {subject}")

            if not np.allclose(
                img.affine,
                reference_affine,
                atol=1e-3,
            ):

                raise ValueError(f"{key}: affine mismatch for subject {subject}")

        arrays.append((data > 0.5).astype(np.float32))

    stack = np.stack(
        arrays,
        axis=0,
    )

    proportion = np.mean(
        stack,
        axis=0,
        dtype=np.float32,
    )

    header = reference_img.header.copy()

    header.set_data_dtype(np.float32)

    output_file = GROUP_FILES[key]

    nib.save(
        nib.Nifti1Image(
            proportion.astype(np.float32),
            reference_affine,
            header,
        ),
        str(output_file),
    )

    print(f"Saved: {output_file}")

    print(f"Subjects: {len(SUBJECTS)}")

    print(f"Maximum proportion: " f"{float(np.max(proportion)):.2f}")

    print(f"Nonzero voxels: " f"{int(np.count_nonzero(proportion > 0))}")


# ==========================================================================================
# MAIN
# ==========================================================================================


def main():

    print("")
    print("============================================================")
    print("Cohort 2 MAKE: mask relationship group maps")
    print("============================================================")

    print(f"Cohort             : Cohort 2")

    print(f"Subjects           : {len(SUBJECTS)}")

    print(f"REBUILD            : {REBUILD}")

    print(f"Output directory   : {OUT_DIR}")

    print("")

    print("C1: T1w vs T2w SynthStrip masks")

    print("C2: T2w refinement")

    print("C3: t2log-strip vs t2log-hybrid masks")

    print("")

    print("No display thresholding or plotting is performed.")

    print("============================================================")

    # --------------------------------------------------------------------------------------
    # Check required external commands
    # --------------------------------------------------------------------------------------

    check_command("fslmaths")

    check_command("applywarp")

    # --------------------------------------------------------------------------------------
    # Subject-level processing
    # --------------------------------------------------------------------------------------

    subject_results = {}

    for subject in SUBJECTS:

        subject_results[subject] = process_subject(subject)

    # --------------------------------------------------------------------------------------
    # Group proportion maps
    # --------------------------------------------------------------------------------------

    for key in [
        "C1_T1",
        "C1_T2",
        "C2_REMOVED",
        "C3_HYBRID",
        "C3_STRIP",
    ]:

        create_group_map(
            key,
            subject_results,
        )

    # --------------------------------------------------------------------------------------
    # Final report
    # --------------------------------------------------------------------------------------

    print("")
    print("============================================================")
    print("Done.")
    print("============================================================")

    print("")
    print("Group proportion maps:")

    for key in [
        "C1_T1",
        "C1_T2",
        "C2_REMOVED",
        "C3_HYBRID",
        "C3_STRIP",
    ]:

        print(f"  {key}: {GROUP_FILES[key]}")

    print("")

    print("No display threshold was applied.")

    print("Use the generated maps for subsequent Cohort 2 analysis or plotting.")

    print("============================================================")


if __name__ == "__main__":
    main()
