#!/bin/bash
# Smooth Cohort 1 cortical maps on individual fsLR32k midthickness surfaces.

SUBJ_LIST="$(python3.10 "$(dirname -- "${BASH_SOURCE[0]}")/../subject_ids.py" C1)" || exit 1

CONDITIONS=("FS6" "FastSurfer" "LogStrip" "LogHybrid")

FWHM=4


declare -A ROOTS
ROOTS=(
    ["FS6"]="/mnt/data/Cohort1/FS6"
    ["FastSurfer"]="/mnt/data/Cohort1/FastSurfer"
    ["LogStrip"]="/mnt/data/Cohort1/LogStrip"
    ["LogHybrid"]="/mnt/data/Cohort1/LogHybrid"
)

declare -A TARGETS
TARGETS=(
    ["thickness"]="thickness_s${FWHM}"
    ["MyelinMap_BC"]="MyelinMap_BC_s${FWHM}"
)

# =========================================================
# Main processing
# =========================================================
echo ">>> Starting CIFTI smoothing for Cohort 1"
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
                -right-surface "${SURF_R}" \
                -fwhm
        done
    done
done

echo ">>> All CIFTI smoothing tasks finished."
