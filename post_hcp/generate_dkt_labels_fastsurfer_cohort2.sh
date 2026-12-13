#!/bin/bash
# Resample each FastSurfer-based condition's DKT labels to fsLR32k for Cohort 2.
# Use the condition-specific MSMSulc sphere and the participant's atlas ROI.
# This overwrites the generated label and dlabel files.

SUBJ_LIST="$(python3.10 "$(dirname -- "${BASH_SOURCE[0]}")/../subject_ids.py" C2)" || exit 1

CONDITIONS=(
    "FastSurfer"
    "LogStrip"
    "LogHybrid"
)

declare -A ROOTS
ROOTS=(
    ["FastSurfer"]="/mnt/data/Cohort2/FastSurfer"
    ["LogStrip"]="/mnt/data/Cohort2/LogStrip"
    ["LogHybrid"]="/mnt/data/Cohort2/LogHybrid"
)

# =========================================================
# Main processing
# =========================================================
for CONDITION in "${CONDITIONS[@]}"; do

    STUDY_FOLDER="${ROOTS[$CONDITION]}"

    echo
    echo "============================================================"
    echo " Processing condition: ${CONDITION}"
    echo "============================================================"

    for SUBJECT in ${SUBJ_LIST}; do

        echo
        echo "------------------------------------------------------------"
        echo " Subject: ${SUBJECT}"
        echo " Condition: ${CONDITION}"
        echo "------------------------------------------------------------"

        T1W_DIR="${STUDY_FOLDER}/${SUBJECT}/T1w"
        MNI_DIR="${STUDY_FOLDER}/${SUBJECT}/MNINonLinear"
        NATIVE_DIR="${MNI_DIR}/Native"
        LOWRES_DIR="${MNI_DIR}/fsaverage_LR32k"

        FS_SUBJECT_DIR="${T1W_DIR}/${SUBJECT}"

        # -----------------------------------------------------
        # Directory checks
        # -----------------------------------------------------
        if [ ! -d "${FS_SUBJECT_DIR}" ]; then
            echo "  Skipping: missing FreeSurfer subject directory"
            echo "    ${FS_SUBJECT_DIR}"
            continue
        fi

        if [ ! -d "${NATIVE_DIR}" ]; then
            echo "  Skipping: missing HCP Native directory"
            echo "    ${NATIVE_DIR}"
            continue
        fi

        if [ ! -d "${LOWRES_DIR}" ]; then
            echo "  Skipping: missing fsaverage_LR32k directory"
            echo "    ${LOWRES_DIR}"
            continue
        fi

        export SUBJECTS_DIR="${T1W_DIR}"

        # =====================================================
        # Generate native DKT annotation if absent
        # =====================================================
        LH_ANNOT="${FS_SUBJECT_DIR}/label/lh.aparc.DKTatlas.annot"
        RH_ANNOT="${FS_SUBJECT_DIR}/label/rh.aparc.DKTatlas.annot"

        if [ ! -f "${LH_ANNOT}" ] || [ ! -f "${RH_ANNOT}" ]; then

            echo "  DKT annotation missing."
            echo "  Generating native DKT annotation with recon-all..."

            recon-all \
                -s "${SUBJECT}" \
                -aparc.DKTatlas \
                -quiet
        else
            echo "  Native DKT annotations already exist."
        fi

        # =====================================================
        # Hemisphere processing
        # =====================================================
        for HEMISPHERE in L R; do

            if [ "${HEMISPHERE}" = "L" ]; then
                HEMI="lh"
                STRUCTURE="CORTEX_LEFT"
            else
                HEMI="rh"
                STRUCTURE="CORTEX_RIGHT"
            fi

            # -------------------------------------------------
            # Native FastSurfer inputs
            # -------------------------------------------------
            ANNOT_FILE="${FS_SUBJECT_DIR}/label/${HEMI}.aparc.DKTatlas.annot"
            WHITE_SURF="${FS_SUBJECT_DIR}/surf/${HEMI}.white"

            # -------------------------------------------------
            # Native GIFTI DKT label
            # -------------------------------------------------
            NATIVE_LABEL="${NATIVE_DIR}/${SUBJECT}.${HEMISPHERE}.aparc.DKTatlas.native.label.gii"

            # -------------------------------------------------
            # HCP v5 registration spheres
            # -------------------------------------------------
            REG_SPHERE="${NATIVE_DIR}/${SUBJECT}.${HEMISPHERE}.sphere.MSMSulc.native.surf.gii"

            TARGET_SPHERE="${LOWRES_DIR}/${SUBJECT}.${HEMISPHERE}.sphere.32k_fs_LR.surf.gii"

            # -------------------------------------------------
            # 32k output label
            # -------------------------------------------------
            TARGET_LABEL="${LOWRES_DIR}/${SUBJECT}.${HEMISPHERE}.aparc.DKTatlas.32k_fs_LR.label.gii"

            # =================================================
            # Input checks
            # =================================================
            if [ ! -f "${ANNOT_FILE}" ]; then
                echo "  ERROR: missing ${HEMISPHERE} DKT annotation"
                echo "    ${ANNOT_FILE}"
                continue
            fi

            if [ ! -f "${WHITE_SURF}" ]; then
                echo "  ERROR: missing ${HEMISPHERE} native white surface"
                echo "    ${WHITE_SURF}"
                continue
            fi

            if [ ! -f "${REG_SPHERE}" ]; then
                echo "  ERROR: missing ${HEMISPHERE} MSMSulc registration sphere"
                echo "    ${REG_SPHERE}"
                continue
            fi

            if [ ! -f "${TARGET_SPHERE}" ]; then
                echo "  ERROR: missing ${HEMISPHERE} 32k target sphere"
                echo "    ${TARGET_SPHERE}"
                continue
            fi

            # =================================================
            # Native FastSurfer DKT annotation -> native GIFTI
            # =================================================
            echo
            echo "  ${HEMISPHERE}: converting native DKT annotation to GIFTI"

            mris_convert \
                --annot "${ANNOT_FILE}" \
                "${WHITE_SURF}" \
                "${NATIVE_LABEL}"

            if [ ! -f "${NATIVE_LABEL}" ]; then
                echo "  ERROR: native DKT GIFTI was not created"
                continue
            fi

            wb_command -set-structure \
                "${NATIVE_LABEL}" \
                "${STRUCTURE}"

            wb_command -set-map-names \
                "${NATIVE_LABEL}" \
                -map 1 "${SUBJECT}_${HEMISPHERE}_aparc.DKTatlas"

            # =================================================
            # Native -> 32k using HCP v5 registration
            # =================================================
            echo "  ${HEMISPHERE}: resampling DKT label to 32k fs_LR"
            echo "    source: sphere.MSMSulc.native"
            echo "    method: BARYCENTRIC -largest"

            wb_command -label-resample \
                "${NATIVE_LABEL}" \
                "${REG_SPHERE}" \
                "${TARGET_SPHERE}" \
                BARYCENTRIC \
                "${TARGET_LABEL}" \
                -largest

            if [ ! -f "${TARGET_LABEL}" ]; then
                echo "  ERROR: 32k DKT label was not created"
                continue
            fi

            wb_command -set-structure \
                "${TARGET_LABEL}" \
                "${STRUCTURE}"

            echo "  ${HEMISPHERE}: finished"
            echo "    ${TARGET_LABEL}"

        done

        # =====================================================
        # Create CIFTI dlabel
        # =====================================================
        LEFT_LABEL="${LOWRES_DIR}/${SUBJECT}.L.aparc.DKTatlas.32k_fs_LR.label.gii"
        RIGHT_LABEL="${LOWRES_DIR}/${SUBJECT}.R.aparc.DKTatlas.32k_fs_LR.label.gii"

        LEFT_ROI="${LOWRES_DIR}/${SUBJECT}.L.atlasroi.32k_fs_LR.shape.gii"
        RIGHT_ROI="${LOWRES_DIR}/${SUBJECT}.R.atlasroi.32k_fs_LR.shape.gii"

        DLABEL="${LOWRES_DIR}/${SUBJECT}.aparc.DKTatlas.32k_fs_LR.dlabel.nii"

        if [ -f "${LEFT_LABEL}" ] &&
            [ -f "${RIGHT_LABEL}" ] &&
            [ -f "${LEFT_ROI}" ] &&
            [ -f "${RIGHT_ROI}" ]; then

            echo
            echo "  Creating CIFTI DKT dlabel"

            wb_command -cifti-create-label \
                "${DLABEL}" \
                -left-label "${LEFT_LABEL}" \
                -roi-left "${LEFT_ROI}" \
                -right-label "${RIGHT_LABEL}" \
                -roi-right "${RIGHT_ROI}"

            if [ -f "${DLABEL}" ]; then

                wb_command -set-map-names \
                    "${DLABEL}" \
                    -map 1 "${SUBJECT}_aparc.DKTatlas"

                echo
                echo "  COMPLETE:"
                echo "    ${DLABEL}"

            else
                echo "  ERROR: CIFTI dlabel was not created"
            fi

        else

            echo
            echo "  ERROR: CIFTI dlabel not created because required"
            echo "         hemisphere label or atlasroi file is missing."

        fi

    done
done

echo
echo "============================================================"
echo " Finished Cohort 2 FastSurfer / LogStrip / LogHybrid DKT conversion"
echo "============================================================"
echo
