#!/bin/bash
# Generate native FS6 DKT annotations if absent, then resample to fsLR32k.
# Restrict the CIFTI labels to the cortical atlas ROI.

SUBJ_LIST="$(python3.10 "$(dirname -- "${BASH_SOURCE[0]}")/../subject_ids.py" C1)" || exit 1

CONDITIONS=("FS6")

declare -A ROOTS
ROOTS=(
    ["FS6"]="/mnt/data/Cohort1/FS6"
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
        NATIVE_DIR="${MNI_DIR}/Native"
        LOWRES_DIR="${MNI_DIR}/fsaverage_LR32k"

        if [ ! -d "${LOWRES_DIR}" ]; then
            echo "  Skipping ${SUBJECT}: missing fsaverage_LR32k directory"
            continue
        fi

        if [ ! -d "${NATIVE_DIR}" ]; then
            echo "  Skipping ${SUBJECT}: missing Native directory"
            continue
        fi

        export SUBJECTS_DIR="${T1W_DIR}"
        FS_SUBJECT_DIR="${T1W_DIR}/${SUBJECT}"

        if [ ! -d "${FS_SUBJECT_DIR}" ]; then
            echo "  Skipping ${SUBJECT}: missing FreeSurfer subject directory"
            continue
        fi

        # =================================================
        # Generate native FreeSurfer DKT annotations
        # =================================================
        if [ ! -f "${FS_SUBJECT_DIR}/label/lh.aparc.DKTatlas.annot" ] ||
            [ ! -f "${FS_SUBJECT_DIR}/label/rh.aparc.DKTatlas.annot" ]; then

            echo "  Generating DKT annotation with recon-all"

            recon-all \
                -s "${SUBJECT}" \
                -aparc.DKTatlas \
                -quiet
        fi

        # =================================================
        # Hemisphere processing
        # =================================================
        for HEMISPHERE in L R; do

            if [ "${HEMISPHERE}" = "L" ]; then
                HEMI="lh"
                STRUCTURE="CORTEX_LEFT"
            else
                HEMI="rh"
                STRUCTURE="CORTEX_RIGHT"
            fi

            # ---------------------------------------------
            # Input/output files
            # ---------------------------------------------
            ANNOT_FILE="${FS_SUBJECT_DIR}/label/${HEMI}.aparc.DKTatlas.annot"
            WHITE_SURF="${FS_SUBJECT_DIR}/surf/${HEMI}.white"

            NATIVE_LABEL="${NATIVE_DIR}/${SUBJECT}.${HEMISPHERE}.aparc.DKTatlas.native.label.gii"

            REG_SPHERE="${NATIVE_DIR}/${SUBJECT}.${HEMISPHERE}.sphere.MSMSulc.native.surf.gii"

            TARGET_SPHERE="${LOWRES_DIR}/${SUBJECT}.${HEMISPHERE}.sphere.32k_fs_LR.surf.gii"

            TARGET_LABEL="${LOWRES_DIR}/${SUBJECT}.${HEMISPHERE}.aparc.DKTatlas.32k_fs_LR.label.gii"

            # ---------------------------------------------
            # Check inputs
            # ---------------------------------------------
            if [ ! -f "${ANNOT_FILE}" ]; then
                echo "  Skipping ${SUBJECT} ${HEMISPHERE}: missing DKT annotation"
                continue
            fi

            if [ ! -f "${WHITE_SURF}" ]; then
                echo "  Skipping ${SUBJECT} ${HEMISPHERE}: missing FreeSurfer white surface"
                continue
            fi

            if [ ! -f "${REG_SPHERE}" ]; then
                echo "  Skipping ${SUBJECT} ${HEMISPHERE}: missing MSMSulc registration sphere"
                echo "    ${REG_SPHERE}"
                continue
            fi

            if [ ! -f "${TARGET_SPHERE}" ]; then
                echo "  Skipping ${SUBJECT} ${HEMISPHERE}: missing 32k target sphere"
                echo "    ${TARGET_SPHERE}"
                continue
            fi

            # =================================================
            # Convert FreeSurfer annotation to native GIFTI
            # =================================================
            echo "  Converting ${HEMISPHERE} DKT annotation to native GIFTI"

            mris_convert \
                --annot "${ANNOT_FILE}" \
                "${WHITE_SURF}" \
                "${NATIVE_LABEL}"

            if [ ! -f "${NATIVE_LABEL}" ]; then
                echo "  ERROR: native DKT label was not created"
                continue
            fi

            # Match HCP native label handling
            wb_command -set-structure \
                "${NATIVE_LABEL}" \
                "${STRUCTURE}"

            wb_command -set-map-names \
                "${NATIVE_LABEL}" \
                -map 1 "${SUBJECT}_${HEMISPHERE}_aparc.DKTatlas"

            # =================================================
            # HCP v5-style label resampling
            # =================================================
            echo "  Resampling ${HEMISPHERE} DKT label to 32k fs_LR"
            echo "    Source sphere : sphere.MSMSulc.native"
            echo "    Method        : BARYCENTRIC -largest"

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

        done

        # =================================================
        # Create CIFTI dlabel using HCP atlasroi masks
        # =================================================
        DLABEL="${LOWRES_DIR}/${SUBJECT}.aparc.DKTatlas.32k_fs_LR.dlabel.nii"

        LEFT_LABEL="${LOWRES_DIR}/${SUBJECT}.L.aparc.DKTatlas.32k_fs_LR.label.gii"
        RIGHT_LABEL="${LOWRES_DIR}/${SUBJECT}.R.aparc.DKTatlas.32k_fs_LR.label.gii"

        LEFT_ROI="${LOWRES_DIR}/${SUBJECT}.L.atlasroi.32k_fs_LR.shape.gii"
        RIGHT_ROI="${LOWRES_DIR}/${SUBJECT}.R.atlasroi.32k_fs_LR.shape.gii"

        if [ -f "${LEFT_LABEL}" ] &&
            [ -f "${RIGHT_LABEL}" ] &&
            [ -f "${LEFT_ROI}" ] &&
            [ -f "${RIGHT_ROI}" ]; then

            echo "  Creating HCP-compatible CIFTI dlabel"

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

                echo "  Finished: ${DLABEL}"

            else
                echo "  ERROR: CIFTI dlabel was not created"
            fi

        else
            echo "  Skipping CIFTI dlabel creation for ${SUBJECT}: missing label or atlasroi file"
        fi

    done
done

echo
echo "=========================================="
echo " Finished DKT atlas conversion for FS6"
echo "=========================================="
echo
