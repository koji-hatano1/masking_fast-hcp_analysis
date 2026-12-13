#!/usr/bin/env bash
set -euo pipefail
# Generate group masks and the AC-based switching region for Figure 1B.
# REBUILD=1 regenerates individual masks. Group masks are always recomputed.

REBUILD=1

# ============================================================
# Configuration
# ============================================================

BASE="/mnt/data/Cohort1"

LOGSTRIP_BASE="${BASE}/LogStrip"
LOGHYBRID_BASE="${BASE}/LogHybrid"

OUTDIR="$(pwd)/Figure1B"
SUBJECT_OUT="${OUTDIR}/subjects"

SUBJ_LIST="$(python3.10 "$(dirname -- "${BASH_SOURCE[0]}")/../subject_ids.py" C1)" || exit 1
read -r -a SUBJECTS <<< "$SUBJ_LIST"

N=${#SUBJECTS[@]}

# ============================================================
# Final group outputs
# ============================================================

LOGSTRIP_SUM="${OUTDIR}/t2log-strip_frequency.nii.gz"
LOGHYBRID_SUM="${OUTDIR}/t2log-hybrid_frequency.nii.gz"

LOGSTRIP_PROP="${OUTDIR}/t2log-strip_proportion.nii.gz"
LOGHYBRID_PROP="${OUTDIR}/t2log-hybrid_proportion.nii.gz"

LOGSTRIP_CONSENSUS="${OUTDIR}/t2log-strip_consensus50.nii.gz"
LOGHYBRID_CONSENSUS="${OUTDIR}/t2log-hybrid_consensus50.nii.gz"

SWITCH_SUM="${OUTDIR}/T1w-switching_frequency.nii.gz"
SWITCH_PROP="${OUTDIR}/T1w-switching_proportion.nii.gz"
SWITCH_CONSENSUS="${OUTDIR}/T1w-switching_consensus50.nii.gz"

# ============================================================
# Validate REBUILD
# ============================================================

if [[ "${REBUILD}" != "0" && "${REBUILD}" != "1" ]]; then
    echo "ERROR: REBUILD must be 0 or 1."
    exit 1
fi

# ============================================================
# Prepare output directories
# ============================================================

mkdir -p "${OUTDIR}"
mkdir -p "${SUBJECT_OUT}"

# ============================================================
# Check required commands
# ============================================================

for CMD in fslmaths applywarp; do

    if ! command -v "${CMD}" > /dev/null 2>&1; then
        echo "ERROR: Required command not found:"
        echo "  ${CMD}"
        exit 1
    fi

done

# ============================================================
# Start
# ============================================================

echo
echo "============================================================"
echo "Figure 1B group-mask generation"
echo "============================================================"
echo "Subjects : ${N}"
echo "REBUILD  : ${REBUILD}"
echo "Output   : ${OUTDIR}"
echo "============================================================"

# ============================================================
# Subject-level processing
# ============================================================

for SUBJ in "${SUBJECTS[@]}"; do

    echo
    echo "------------------------------------------------------------"
    echo "Subject: ${SUBJ}"
    echo "------------------------------------------------------------"

    SUB_OUT="${SUBJECT_OUT}/${SUBJ}"
    mkdir -p "${SUB_OUT}"

    # --------------------------------------------------------
    # Input masks
    # --------------------------------------------------------

    LOGSTRIP_MASK="${LOGSTRIP_BASE}/${SUBJ}/T1w/MaskAnalysis/t2log-strip_mask.nii.gz"

    LOGHYBRID_MASK="${LOGHYBRID_BASE}/${SUBJ}/T1w/MaskAnalysis/t2log-hybrid_mask.nii.gz"

    SWITCH_MASK="${LOGHYBRID_BASE}/${SUBJ}/T1w/MaskAnalysis/AC_InferiorAnterior_SwitchingZone.nii.gz"

    # --------------------------------------------------------
    # MNI transform
    # --------------------------------------------------------

    MNI_DIR="${LOGHYBRID_BASE}/${SUBJ}/MNINonLinear"

    WARP="${MNI_DIR}/xfms/acpc_dc2standard.nii.gz"
    REF="${MNI_DIR}/T1w_restore.nii.gz"

    # --------------------------------------------------------
    # Required files
    # --------------------------------------------------------

    for F in \
        "${LOGSTRIP_MASK}" \
        "${LOGHYBRID_MASK}" \
        "${SWITCH_MASK}" \
        "${WARP}" \
        "${REF}"
    do

        if [[ ! -f "${F}" ]]; then
            echo "ERROR: Missing file:"
            echo "  ${F}"
            exit 1
        fi

    done

    # --------------------------------------------------------
    # Subject-level output files
    # --------------------------------------------------------

    LOGSTRIP_NATIVE="${SUB_OUT}/${SUBJ}_t2log-strip_native.nii.gz"
    LOGSTRIP_MNI="${SUB_OUT}/${SUBJ}_t2log-strip_MNI.nii.gz"

    LOGHYBRID_NATIVE="${SUB_OUT}/${SUBJ}_t2log-hybrid_native.nii.gz"
    LOGHYBRID_MNI="${SUB_OUT}/${SUBJ}_t2log-hybrid_MNI.nii.gz"

    SWITCH_NATIVE="${SUB_OUT}/${SUBJ}_T1w-switching_native.nii.gz"
    SWITCH_MNI="${SUB_OUT}/${SUBJ}_T1w-switching_MNI.nii.gz"

    # --------------------------------------------------------
    # Reuse existing subject-level outputs when possible
    # --------------------------------------------------------

    if [[ "${REBUILD}" == "0" ]] &&
        [[ -f "${LOGSTRIP_MNI}" ]] &&
        [[ -f "${LOGHYBRID_MNI}" ]] &&
        [[ -f "${SWITCH_MNI}" ]]
    then

        echo "Existing subject-level MNI outputs found."
        echo "Skipping subject-level regeneration."

        continue

    fi

    # --------------------------------------------------------
    # Native-space binary masks
    # --------------------------------------------------------

    fslmaths \
        "${LOGSTRIP_MASK}" \
        -bin \
        "${LOGSTRIP_NATIVE}"

    fslmaths \
        "${LOGHYBRID_MASK}" \
        -bin \
        "${LOGHYBRID_NATIVE}"

    fslmaths \
        "${SWITCH_MASK}" \
        -bin \
        "${SWITCH_NATIVE}"

    # --------------------------------------------------------
    # Transform to MNI space
    # --------------------------------------------------------

    applywarp \
        --rel \
        --interp=nn \
        -i "${LOGSTRIP_NATIVE}" \
        -r "${REF}" \
        -w "${WARP}" \
        -o "${LOGSTRIP_MNI}"

    applywarp \
        --rel \
        --interp=nn \
        -i "${LOGHYBRID_NATIVE}" \
        -r "${REF}" \
        -w "${WARP}" \
        -o "${LOGHYBRID_MNI}"

    applywarp \
        --rel \
        --interp=nn \
        -i "${SWITCH_NATIVE}" \
        -r "${REF}" \
        -w "${WARP}" \
        -o "${SWITCH_MNI}"

    # --------------------------------------------------------
    # Ensure strict binary masks after transformation
    # --------------------------------------------------------

    fslmaths \
        "${LOGSTRIP_MNI}" \
        -bin \
        "${LOGSTRIP_MNI}"

    fslmaths \
        "${LOGHYBRID_MNI}" \
        -bin \
        "${LOGHYBRID_MNI}"

    fslmaths \
        "${SWITCH_MNI}" \
        -bin \
        "${SWITCH_MNI}"

done

# ============================================================
# Group frequency maps
# ============================================================

echo
echo "============================================================"
echo "Generating group frequency maps"
echo "============================================================"

FIRST="${SUBJECTS[0]}"

cp \
    "${SUBJECT_OUT}/${FIRST}/${FIRST}_t2log-strip_MNI.nii.gz" \
    "${LOGSTRIP_SUM}"

cp \
    "${SUBJECT_OUT}/${FIRST}/${FIRST}_t2log-hybrid_MNI.nii.gz" \
    "${LOGHYBRID_SUM}"

cp \
    "${SUBJECT_OUT}/${FIRST}/${FIRST}_T1w-switching_MNI.nii.gz" \
    "${SWITCH_SUM}"

for SUBJ in "${SUBJECTS[@]:1}"; do

    fslmaths \
        "${LOGSTRIP_SUM}" \
        -add "${SUBJECT_OUT}/${SUBJ}/${SUBJ}_t2log-strip_MNI.nii.gz" \
        "${LOGSTRIP_SUM}"

    fslmaths \
        "${LOGHYBRID_SUM}" \
        -add "${SUBJECT_OUT}/${SUBJ}/${SUBJ}_t2log-hybrid_MNI.nii.gz" \
        "${LOGHYBRID_SUM}"

    fslmaths \
        "${SWITCH_SUM}" \
        -add "${SUBJECT_OUT}/${SUBJ}/${SUBJ}_T1w-switching_MNI.nii.gz" \
        "${SWITCH_SUM}"

done

# ============================================================
# Group proportion maps
# ============================================================

echo
echo "Generating group proportion maps"

fslmaths \
    "${LOGSTRIP_SUM}" \
    -div "${N}" \
    "${LOGSTRIP_PROP}"

fslmaths \
    "${LOGHYBRID_SUM}" \
    -div "${N}" \
    "${LOGHYBRID_PROP}"

fslmaths \
    "${SWITCH_SUM}" \
    -div "${N}" \
    "${SWITCH_PROP}"

# ============================================================
# 50% consensus masks
# ============================================================

echo
echo "Generating 50% consensus masks"

fslmaths \
    "${LOGSTRIP_PROP}" \
    -thr 0.5 \
    -bin \
    "${LOGSTRIP_CONSENSUS}"

fslmaths \
    "${LOGHYBRID_PROP}" \
    -thr 0.5 \
    -bin \
    "${LOGHYBRID_CONSENSUS}"

fslmaths \
    "${SWITCH_PROP}" \
    -thr 0.5 \
    -bin \
    "${SWITCH_CONSENSUS}"

# ============================================================
# Summary
# ============================================================

echo
echo "============================================================"
echo "Figure 1B group-mask generation complete"
echo "============================================================"
echo
echo "Group frequency maps:"
echo "  ${LOGSTRIP_SUM}"
echo "  ${LOGHYBRID_SUM}"
echo "  ${SWITCH_SUM}"
echo
echo "Group proportion maps:"
echo "  ${LOGSTRIP_PROP}"
echo "  ${LOGHYBRID_PROP}"
echo "  ${SWITCH_PROP}"
echo
echo "50% consensus masks:"
echo "  ${LOGSTRIP_CONSENSUS}"
echo "  ${LOGHYBRID_CONSENSUS}"
echo "  ${SWITCH_CONSENSUS}"
echo
echo "Output directory:"
echo "  ${OUTDIR}"
echo "============================================================"
