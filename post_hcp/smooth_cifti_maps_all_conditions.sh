#!/bin/bash

# =========================================================
# Purpose
# =========================================================
# This script applies surface-based CIFTI smoothing to cortical thickness,
# corrected cortical thickness, and bias-corrected myelin maps for all
# processing conditions used in the manuscript.
#
# The smoothing is performed on the HCP 32k fs_LR surface using Workbench
# `wb_command -cifti-smoothing` and subject-specific midthickness surfaces.
#
# This script assumes that HCP-style fs_LR32k outputs have already been
# generated for each processing condition.

# =========================================================
# Configuration
# =========================================================
SUBJ_LIST="sub-001 sub-002 sub-003 sub-004 sub-005 sub-006 sub-007 sub-008 sub-009 sub-010"

CONDITIONS=("FS6" "FS7" "FastSurfer" "LogStrip" "LogHybrid")

FWHM=4

# Maps to be smoothed.
# thickness and MyelinMap_BC were used in the main analyses.
# corrThickness is included as an auxiliary HCP-derived thickness map
# for completeness and downstream compatibility.

declare -A ROOTS
ROOTS=(
    ["FS6"]="/path/to/processed_data/FS6"
    ["FS7"]="/path/to/processed_data/FS7"
    ["FastSurfer"]="/path/to/processed_data/FastSurfer"
    ["LogStrip"]="/path/to/processed_data/t2log-strip"
    ["LogHybrid"]="/path/to/processed_data/t2log-hybrid"
)

declare -A TARGETS
TARGETS=(
    ["thickness"]="thickness_s${FWHM}"
    ["corrThickness"]="corrThickness_s${FWHM}"
    ["MyelinMap_BC"]="MyelinMap_BC_s${FWHM}"
)

# =========================================================
# Main processing
# =========================================================
echo ">>> Starting CIFTI smoothing for all manuscript conditions"
echo ">>> FWHM: ${FWHM} mm"

for SUBJECT in ${SUBJ_LIST}; do
    for CONDITION in "${CONDITIONS[@]}"; do
        ROOT="${ROOTS[$CONDITION]}"
        DIR="${ROOT}/${SUBJECT}/MNINonLinear/fsaverage_LR32k"

        SURF_L="${DIR}/${SUBJECT}.L.midthickness.32k_fs_LR.surf.gii"
        SURF_R="${DIR}/${SUBJECT}.R.midthickness.32k_fs_LR.surf.gii"

        if [ ! -d "${DIR}" ]; then
            echo "  [Skip] ${CONDITION} ${SUBJECT}: missing fsaverage_LR32k directory"
            continue
        fi

        if [ ! -f "${SURF_L}" ] || [ ! -f "${SURF_R}" ]; then
            echo "  [Skip] ${CONDITION} ${SUBJECT}: missing midthickness surface"
            continue
        fi

        echo "------------------------------------------"
        echo " Processing: ${CONDITION} | ${SUBJECT}"
        echo "------------------------------------------"

        for BASE in "${!TARGETS[@]}"; do
            SUFFIX="${TARGETS[$BASE]}"

            IN_FILE="${DIR}/${SUBJECT}.${BASE}.32k_fs_LR.dscalar.nii"
            OUT_FILE="${DIR}/${SUBJECT}.${SUFFIX}.32k_fs_LR.dscalar.nii"

            if [ ! -f "${IN_FILE}" ]; then
                echo "    [Skip] Missing input: ${BASE}"
                continue
            fi

            echo "    Smoothing: ${BASE} -> ${SUFFIX}"

            wb_command -cifti-smoothing \
                "${IN_FILE}" \
                "${FWHM}" "${FWHM}" COLUMN \
                "${OUT_FILE}" \
                -left-surface "${SURF_L}" \
                -right-surface "${SURF_R}"
        done
    done
done

echo ">>> All CIFTI smoothing tasks finished."
