#!/bin/bash

# =========================================================
# Purpose
# =========================================================
# This script generates HCP-compatible DKT atlas-based label files for
# FastSurfer-based workflows, including FastSurfer, LogStrip, and LogHybrid.
#
# These workflows already provide DKT annotation outputs. This script converts
# the annotation files to native-space GIFTI label files, resamples them to the
# HCP 32k fs_LR mesh, and combines the left and right hemisphere labels into a
# CIFTI dlabel file.
#
# This script assumes that FastSurfer-based reconstruction and HCP
# PostFreeSurfer-style surface registration steps have already been completed.

# =========================================================
# Configuration
# =========================================================
SUBJ_LIST="sub-001 sub-002 sub-003 sub-004 sub-005 sub-006 sub-007 sub-008 sub-009 sub-010"

CONDITIONS=("FastSurfer" "LogStrip" "LogHybrid")

declare -A ROOTS
ROOTS=(
    ["FastSurfer"]="/path/to/processed_data/FastSurfer"
    ["LogStrip"]="/path/to/processed_data/t2log-strip"
    ["LogHybrid"]="/path/to/processed_data/t2log-hybrid"
)

# =========================================================
# Main processing
# =========================================================
for CONDITION in "${CONDITIONS[@]}"; do
    ROOT="${ROOTS[$CONDITION]}"

    echo "=========================================="
    echo " Processing FastSurfer-based output: ${CONDITION}"
    echo "=========================================="

    for SUBJECT in ${SUBJ_LIST}; do
        T1W_DIR="${ROOT}/${SUBJECT}/T1w"
        MNI_DIR="${ROOT}/${SUBJECT}/MNINonLinear"
        LOWRES_DIR="${MNI_DIR}/fsaverage_LR32k"

        if [ ! -d "${LOWRES_DIR}" ]; then
            echo "  Skipping ${SUBJECT}: missing fsaverage_LR32k directory"
            continue
        fi

        for HEMISPHERE in L R; do
            if [ "${HEMISPHERE}" = "L" ]; then
                HEMI="lh"
            else
                HEMI="rh"
            fi

            NATIVE_LABEL="${T1W_DIR}/${SUBJECT}.${HEMISPHERE}.aparc.DKTatlas.native.label.gii"
            TARGET_LABEL="${LOWRES_DIR}/${SUBJECT}.${HEMISPHERE}.aparc.DKTatlas.32k_fs_LR.label.gii"

            if [ -f "${TARGET_LABEL}" ]; then
                continue
            fi

            ANNOT_FILE=$(find "${ROOT}/${SUBJECT}" -name "${HEMI}.aparc.DKTatlas.annot" | head -n 1)
            WHITE_SURF=$(find "${ROOT}/${SUBJECT}" -name "${HEMI}.white" | grep -v "32k" | head -n 1)

            if [ ! -f "${ANNOT_FILE}" ]; then
                echo "  Skipping ${SUBJECT} ${HEMISPHERE}: missing DKT annotation"
                continue
            fi

            if [ ! -f "${WHITE_SURF}" ]; then
                echo "  Skipping ${SUBJECT} ${HEMISPHERE}: missing white surface"
                continue
            fi

            NATIVE_SPHERE=$(ls \
                "${MNI_DIR}/Native/${SUBJECT}.${HEMISPHERE}.sphere.reg.native.surf.gii" \
                "${MNI_DIR}/Native/${HEMISPHERE}.sphere.reg.native.surf.gii" \
                2>/dev/null | head -n 1)

            TARGET_SPHERE=$(ls \
                "${LOWRES_DIR}/${SUBJECT}.${HEMISPHERE}.sphere.32k_fs_LR.surf.gii" \
                "${LOWRES_DIR}/${HEMISPHERE}.sphere.32k_fs_LR.surf.gii" \
                2>/dev/null | head -n 1)

            NATIVE_WHITE=$(ls \
                "${MNI_DIR}/Native/${SUBJECT}.${HEMISPHERE}.white.native.surf.gii" \
                "${MNI_DIR}/Native/${HEMISPHERE}.white.native.surf.gii" \
                2>/dev/null | head -n 1)

            TARGET_WHITE=$(ls \
                "${LOWRES_DIR}/${SUBJECT}.${HEMISPHERE}.white.32k_fs_LR.surf.gii" \
                "${LOWRES_DIR}/${HEMISPHERE}.white.32k_fs_LR.surf.gii" \
                2>/dev/null | head -n 1)

            if [ ! -f "${NATIVE_SPHERE}" ] || [ ! -f "${TARGET_SPHERE}" ]; then
                echo "  Skipping ${SUBJECT} ${HEMISPHERE}: missing sphere files"
                continue
            fi

            if [ ! -f "${NATIVE_WHITE}" ] || [ ! -f "${TARGET_WHITE}" ]; then
                echo "  Skipping ${SUBJECT} ${HEMISPHERE}: missing area surface files"
                continue
            fi

            echo "  Converting ${CONDITION} ${SUBJECT} ${HEMISPHERE} annotation to native-space GIFTI label"
            mris_convert \
                --annot "${ANNOT_FILE}" \
                "${WHITE_SURF}" \
                "${NATIVE_LABEL}"

            echo "  Resampling ${CONDITION} ${SUBJECT} ${HEMISPHERE} label to 32k fs_LR"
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

        if [ -f "${DLABEL}" ]; then
            continue
        fi

        if [ -f "${LEFT_LABEL}" ] && [ -f "${RIGHT_LABEL}" ]; then
            echo "  Creating combined CIFTI dlabel for ${CONDITION} ${SUBJECT}"
            wb_command -cifti-create-label \
                "${DLABEL}" \
                -left-label "${LEFT_LABEL}" \
                -right-label "${RIGHT_LABEL}"

            echo "  Finished: ${DLABEL}"
        else
            echo "  Skipping CIFTI dlabel creation for ${CONDITION} ${SUBJECT}: missing hemisphere label file"
        fi
    done
done

echo "Success! DKT atlas-based labels were generated for FastSurfer-based workflows."
