#!/bin/bash

# =========================================================
# Purpose
# =========================================================
# This script generates HCP-compatible DKT atlas-based label files for
# FreeSurfer-based HCP outputs, including FS6 and FS7.
#
# The script generates DKT annotations using recon-all, converts the
# FreeSurfer annotation files to native-space GIFTI label files, resamples
# them to the HCP 32k fs_LR mesh, and combines the left and right hemisphere
# labels into a CIFTI dlabel file.
#
# This script assumes that the main FreeSurfer reconstruction and HCP
# surface registration steps have already been completed.

# =========================================================
# Configuration
# =========================================================
SUBJ_LIST="sub-001 sub-002 sub-003 sub-004 sub-005 sub-006 sub-007 sub-008 sub-009 sub-010"

CONDITIONS=("FS6" "FS7")

declare -A ROOTS
ROOTS=(
    ["FS6"]="/path/to/processed_data/FS6"
    ["FS7"]="/path/to/processed_data/FS7"
)

# =========================================================
# Main processing
# =========================================================
for CONDITION in "${CONDITIONS[@]}"; do
    STUDY_FOLDER="${ROOTS[$CONDITION]}"

    echo "=========================================="
    echo " Processing FreeSurfer-based output: ${CONDITION}"
    echo "=========================================="

    for SUBJECT in ${SUBJ_LIST}; do
        echo "------------------------------------------"
        echo " Generating DKT atlas-based labels for: ${SUBJECT}"
        echo "------------------------------------------"

        T1W_DIR="${STUDY_FOLDER}/${SUBJECT}/T1w"
        MNI_DIR="${STUDY_FOLDER}/${SUBJECT}/MNINonLinear"
        LOWRES_DIR="${MNI_DIR}/fsaverage_LR32k"

        if [ ! -d "${LOWRES_DIR}" ]; then
            echo "  Skipping ${SUBJECT}: missing fsaverage_LR32k directory"
            continue
        fi

        export SUBJECTS_DIR="${T1W_DIR}"
        FS_SUBJECT_DIR="${T1W_DIR}/${SUBJECT}"

        if [ ! -d "${FS_SUBJECT_DIR}" ]; then
            echo "  Skipping ${SUBJECT}: missing FreeSurfer subject directory"
            continue
        fi

        if [ ! -f "${FS_SUBJECT_DIR}/label/lh.aparc.DKTatlas.annot" ]; then
            echo "  Generating DKT annotation with recon-all"
            recon-all -s "${SUBJECT}" -aparc.DKTatlas -quiet
        fi

        for HEMISPHERE in L R; do
            if [ "${HEMISPHERE}" = "L" ]; then
                HEMI="lh"
            else
                HEMI="rh"
            fi

            NATIVE_LABEL="${T1W_DIR}/${SUBJECT}.${HEMISPHERE}.aparc.DKTatlas.native.label.gii"
            TARGET_LABEL="${LOWRES_DIR}/${SUBJECT}.${HEMISPHERE}.aparc.DKTatlas.32k_fs_LR.label.gii"

            ANNOT_FILE="${FS_SUBJECT_DIR}/label/${HEMI}.aparc.DKTatlas.annot"
            WHITE_SURF="${FS_SUBJECT_DIR}/surf/${HEMI}.white"

            NATIVE_SPHERE="${MNI_DIR}/Native/${SUBJECT}.${HEMISPHERE}.sphere.reg.native.surf.gii"
            TARGET_SPHERE="${LOWRES_DIR}/${SUBJECT}.${HEMISPHERE}.sphere.32k_fs_LR.surf.gii"

            NATIVE_WHITE="${MNI_DIR}/Native/${SUBJECT}.${HEMISPHERE}.white.native.surf.gii"
            TARGET_WHITE="${LOWRES_DIR}/${SUBJECT}.${HEMISPHERE}.white.32k_fs_LR.surf.gii"

            if [ ! -f "${ANNOT_FILE}" ]; then
                echo "  Skipping ${SUBJECT} ${HEMISPHERE}: missing annotation file"
                continue
            fi

            if [ ! -f "${WHITE_SURF}" ]; then
                echo "  Skipping ${SUBJECT} ${HEMISPHERE}: missing white surface"
                continue
            fi

            if [ ! -f "${NATIVE_SPHERE}" ] || [ ! -f "${TARGET_SPHERE}" ]; then
                echo "  Skipping ${SUBJECT} ${HEMISPHERE}: missing sphere files"
                continue
            fi

            if [ ! -f "${NATIVE_WHITE}" ] || [ ! -f "${TARGET_WHITE}" ]; then
                echo "  Skipping ${SUBJECT} ${HEMISPHERE}: missing area surface files"
                continue
            fi

            echo "  Converting ${HEMISPHERE} annotation to native-space GIFTI label"
            mris_convert \
                --annot "${ANNOT_FILE}" \
                "${WHITE_SURF}" \
                "${NATIVE_LABEL}"

            echo "  Resampling ${HEMISPHERE} label to 32k fs_LR"
            wb_command -label-resample \
                "${NATIVE_LABEL}" \
                "${NATIVE_SPHERE}" \
                "${TARGET_SPHERE}" \
                ADAP_BARY_AREA \
                "${TARGET_LABEL}" \
                -area-surfs \
                "${NATIVE_WHITE}" \
                "${TARGET_WHITE}"
        done

        DLABEL="${LOWRES_DIR}/${SUBJECT}.aparc.DKTatlas.32k_fs_LR.dlabel.nii"
        LEFT_LABEL="${LOWRES_DIR}/${SUBJECT}.L.aparc.DKTatlas.32k_fs_LR.label.gii"
        RIGHT_LABEL="${LOWRES_DIR}/${SUBJECT}.R.aparc.DKTatlas.32k_fs_LR.label.gii"

        if [ -f "${LEFT_LABEL}" ] && [ -f "${RIGHT_LABEL}" ]; then
            echo "  Creating combined CIFTI dlabel"
            wb_command -cifti-create-label \
                "${DLABEL}" \
                -left-label "${LEFT_LABEL}" \
                -right-label "${RIGHT_LABEL}"

            echo "  Finished: ${DLABEL}"
        else
            echo "  Skipping CIFTI dlabel creation for ${SUBJECT}: missing hemisphere label file"
        fi
    done
done

echo "Success! DKT atlas-based labels were generated for FreeSurfer-based HCP outputs."
