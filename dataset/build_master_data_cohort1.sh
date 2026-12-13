#!/bin/bash
# Build Cohort 1 CSV files for cortical measures, ribbon Dice and symmetric surface distances.

SUBJ_LIST="$(python3.10 "$(dirname -- "${BASH_SOURCE[0]}")/../subject_ids.py" C1)" || exit 1

CONDITIONS=(
    "FastSurfer"
    "LogStrip"
    "LogHybrid"
    "FS6"
)

declare -A ROOTS
ROOTS=(
    ["FastSurfer"]="/mnt/data/Cohort1/FastSurfer"
    ["LogStrip"]="/mnt/data/Cohort1/LogStrip"
    ["LogHybrid"]="/mnt/data/Cohort1/LogHybrid"
    ["FS6"]="/mnt/data/Cohort1/FS6"
)

# Comparisons with FastSurfer and the direct LogHybrid vs LogStrip comparison.

COMPARISONS=(
    "LogStrip FastSurfer"
    "LogHybrid FastSurfer"
    "FS6 FastSurfer"
    "LogHybrid LogStrip"
)

# ============================================================
# Output files
# ============================================================

MASTER_CSV="master_dataset_Cohort1.csv"

LOG_RUN="run_Cohort1.log"
LOG_ERR="error_Cohort1.log"

: > "$LOG_RUN"
: > "$LOG_ERR"

echo \
    "Subj,Condition,Hemi,Thick_Mean,Thick_SD,MyelinBC_Mean,MyelinBC_SD" \
    > "$MASTER_CSV"

# ============================================================
# Logging functions
# ============================================================

log_run() {
    echo \
        "[$(date '+%Y-%m-%d %H:%M:%S')] $1" \
        >> "$LOG_RUN"
}

log_err() {
    echo \
        "[$(date '+%Y-%m-%d %H:%M:%S')] [WARN] $1" \
        >> "$LOG_ERR"
}

# ============================================================
# Metric statistics
# ============================================================

# Return the mean value within the atlas ROI.
get_mean() {

    local metric="$1"
    local roi="$2"
    local value

    if [[ ! -f "$metric" ]]; then

        log_err \
            "Missing metric file: $metric"

        echo "NaN"
        return

    fi

    if [[ ! -f "$roi" ]]; then

        log_err \
            "Missing ROI file: $roi"

        echo "NaN"
        return

    fi

    value=$(
        wb_command \
            -metric-stats \
            "$metric" \
            -reduce MEAN \
            -roi "$roi" \
            2>> "$LOG_ERR"
    )

    if [[ -z "$value" ]]; then

        log_err \
            "Mean calculation failed: $metric with ROI $roi"

        echo "NaN"

    else

        echo "$value"

    fi
}

# Return the standard deviation within the atlas ROI.
get_sd() {

    local metric="$1"
    local roi="$2"
    local value

    if [[ ! -f "$metric" ]]; then

        log_err \
            "Missing metric file: $metric"

        echo "NaN"
        return

    fi

    if [[ ! -f "$roi" ]]; then

        log_err \
            "Missing ROI file: $roi"

        echo "NaN"
        return

    fi

    value=$(
        wb_command \
            -metric-stats \
            "$metric" \
            -reduce STDEV \
            -roi "$roi" \
            2>> "$LOG_ERR"
    )

    if [[ -z "$value" ]]; then

        log_err \
            "SD calculation failed: $metric with ROI $roi"

        echo "NaN"

    else

        echo "$value"

    fi
}

# ============================================================
# Native surface distance
# ============================================================

# Return the symmetric mean absolute native surface distance.
#
# Symmetric surface distance calculation:
#
#   surface 1 -> surface 2
#   surface 2 -> surface 1
#
# Absolute distances are averaged in each direction, and the
# mean of the two directional values is returned.
#
get_symmetric_surface_distance() {

    local surf1="$1"
    local surf2="$2"
    local prefix="$3"

    local tmp_fwd="${prefix}_fwd.shape.gii"
    local tmp_rev="${prefix}_rev.shape.gii"

    local d_fwd
    local d_rev

    if [[ ! -f "$surf1" ]]; then

        log_err \
            "Missing surface file: $surf1"

        echo "NaN"
        return

    fi

    if [[ ! -f "$surf2" ]]; then

        log_err \
            "Missing surface file: $surf2"

        echo "NaN"
        return

    fi

    wb_command \
        -signed-distance-to-surface \
        "$surf1" \
        "$surf2" \
        "$tmp_fwd" \
        > /dev/null \
        2>> "$LOG_ERR"

    wb_command \
        -signed-distance-to-surface \
        "$surf2" \
        "$surf1" \
        "$tmp_rev" \
        > /dev/null \
        2>> "$LOG_ERR"

    if [[ ! -f "$tmp_fwd" || ! -f "$tmp_rev" ]]; then

        log_err \
            "Surface distance command failed: $surf1 vs $surf2"

        rm -f \
            "$tmp_fwd" \
            "$tmp_rev"

        echo "NaN"
        return

    fi

    wb_command \
        -metric-math \
        "abs(x)" \
        "$tmp_fwd" \
        -var x "$tmp_fwd" \
        > /dev/null \
        2>> "$LOG_ERR"

    wb_command \
        -metric-math \
        "abs(x)" \
        "$tmp_rev" \
        -var x "$tmp_rev" \
        > /dev/null \
        2>> "$LOG_ERR"

    d_fwd=$(
        wb_command \
            -metric-stats \
            "$tmp_fwd" \
            -reduce MEAN \
            2>> "$LOG_ERR"
    )

    d_rev=$(
        wb_command \
            -metric-stats \
            "$tmp_rev" \
            -reduce MEAN \
            2>> "$LOG_ERR"
    )

    rm -f \
        "$tmp_fwd" \
        "$tmp_rev"

    if [[ -z "$d_fwd" || -z "$d_rev" ]]; then

        log_err \
            "Surface distance mean failed: $surf1 vs $surf2"

        echo "NaN"
        return

    fi

    awk \
        -v a="$d_fwd" \
        -v b="$d_rev" \
        'BEGIN { print (a + b) / 2 }'
}

# ============================================================
# Start
# ============================================================

log_run \
    "Started Cohort 1 manuscript dataset generation"

log_run \
    "FastSurfer is the common baseline for main comparisons"

log_run \
    "LogHybrid vs LogStrip is included as an additional direct comparison"

# ============================================================
# Step 1
# Summary statistics
# ============================================================

log_run \
    "Step 1 started: summary statistics"

echo \
    ">>> Step 1: Summary statistics"

for SUBJ in $SUBJ_LIST; do

    log_run \
        "Step 1 subject: ${SUBJ}"

    echo \
        "  Subject ${SUBJ}"

    for COND in "${CONDITIONS[@]}"; do

        ROOT="${ROOTS[$COND]}"

        DIR="${ROOT}/${SUBJ}/MNINonLinear/fsaverage_LR32k"

        for HEMI in L R; do

            ROI="${DIR}/${SUBJ}.${HEMI}.atlasroi.32k_fs_LR.shape.gii"

            F_T="${DIR}/${SUBJ}.${HEMI}.thickness.32k_fs_LR.shape.gii"

            F_B="${DIR}/${SUBJ}.${HEMI}.MyelinMap_BC.32k_fs_LR.func.gii"

            TM=$(
                get_mean \
                    "$F_T" \
                    "$ROI"
            )

            TS=$(
                get_sd \
                    "$F_T" \
                    "$ROI"
            )

            BM=$(
                get_mean \
                    "$F_B" \
                    "$ROI"
            )

            BS=$(
                get_sd \
                    "$F_B" \
                    "$ROI"
            )

            echo \
                "${SUBJ},${COND},${HEMI},${TM},${TS},${BM},${BS}" \
                >> "$MASTER_CSV"

        done

    done

done

log_run \
    "Step 1 completed"

# ============================================================
# Step 2
# Pairwise comparisons
# ============================================================

log_run \
    "Step 2 started: pairwise comparisons"

echo \
    ">>> Step 2: Pairwise comparisons"

for PAIR in "${COMPARISONS[@]}"; do

    read -r C1 C2 <<< "$PAIR"

    OUT_CSV="comparison_Cohort1_${C1}_vs_${C2}.csv"

    log_run \
        "Comparison started: ${C1} vs ${C2}"

    echo \
        "  Comparing ${C1} vs ${C2} -> ${OUT_CSV}"

    echo \
        "Subj,Dice_L,Dice_R,Dist_L_Pial,Dist_R_Pial,Dist_L_White,Dist_R_White" \
        > "$OUT_CSV"

    for SUBJ in $SUBJ_LIST; do

        D_L="NaN"
        D_R="NaN"

        DLP="NaN"
        DRP="NaN"

        DLW="NaN"
        DRW="NaN"

        # ----------------------------------------------------
        # Ribbon Dice
        # ----------------------------------------------------

        RIB1="${ROOTS[$C1]}/${SUBJ}/MNINonLinear/ribbon.nii.gz"

        RIB2="${ROOTS[$C2]}/${SUBJ}/MNINonLinear/ribbon.nii.gz"

        if [[ -f "$RIB1" && -f "$RIB2" ]]; then

            TMP_D="tmp_${SUBJ}_${C1}_vs_${C2}_dice.txt"

            mri_compute_seg_overlap \
                "$RIB1" \
                "$RIB2" \
                > "$TMP_D" \
                2>> "$LOG_ERR"

            D_L=$(
                sed -n \
                    '/Dice Coefficients:/,$p' \
                    "$TMP_D" |
                    grep \
                        "label 3 =" |
                    awk \
                        '{print $4}'
            )

            D_R=$(
                sed -n \
                    '/Dice Coefficients:/,$p' \
                    "$TMP_D" |
                    grep \
                        "label 42 =" |
                    awk \
                        '{print $4}'
            )

            if [[ -z "$D_L" ]]; then

                D_L="NaN"

                log_err \
                    "Dice_L extraction failed: ${SUBJ} ${C1} vs ${C2}"

            fi

            if [[ -z "$D_R" ]]; then

                D_R="NaN"

                log_err \
                    "Dice_R extraction failed: ${SUBJ} ${C1} vs ${C2}"

            fi

            rm -f \
                "$TMP_D"

        else

            if [[ ! -f "$RIB1" ]]; then

                log_err \
                    "Missing ribbon file: $RIB1"

            fi

            if [[ ! -f "$RIB2" ]]; then

                log_err \
                    "Missing ribbon file: $RIB2"

            fi

        fi

        # ----------------------------------------------------
        # Native surface placement
        # ----------------------------------------------------

        for HEMI in L R; do

            for SURF in pial white; do

                S1="${ROOTS[$C1]}/${SUBJ}/T1w/Native/${SUBJ}.${HEMI}.${SURF}.native.surf.gii"

                S2="${ROOTS[$C2]}/${SUBJ}/T1w/Native/${SUBJ}.${HEMI}.${SURF}.native.surf.gii"

                TMP_PREFIX="tmp_${SUBJ}_${C1}_vs_${C2}_${HEMI}_${SURF}_native_dist"

                DIST=$(
                    get_symmetric_surface_distance \
                        "$S1" \
                        "$S2" \
                        "$TMP_PREFIX"
                )

                if [[ "$HEMI" = "L" && "$SURF" = "pial" ]]; then

                    DLP="$DIST"

                elif [[ "$HEMI" = "L" && "$SURF" = "white" ]]; then

                    DLW="$DIST"

                elif [[ "$HEMI" = "R" && "$SURF" = "pial" ]]; then

                    DRP="$DIST"

                elif [[ "$HEMI" = "R" && "$SURF" = "white" ]]; then

                    DRW="$DIST"

                fi

            done

        done

        echo \
            "${SUBJ},${D_L},${D_R},${DLP},${DRP},${DLW},${DRW}" \
            >> "$OUT_CSV"

    done

    log_run \
        "Comparison completed: ${C1} vs ${C2}"

done

log_run \
    "Step 2 completed"

log_run \
    "Finished Cohort 1 manuscript dataset generation"

# ============================================================
# Finish
# ============================================================

echo
echo \
    "Done! Cohort 1 manuscript datasets have been generated."

echo \
    "Master dataset: ${MASTER_CSV}"

echo \
    "Pairwise comparisons:"

for PAIR in "${COMPARISONS[@]}"; do

    read -r C1 C2 <<< "$PAIR"

    echo \
        "  comparison_Cohort1_${C1}_vs_${C2}.csv"

done

echo \
    "Run log: ${LOG_RUN}"

echo \
    "Error log: ${LOG_ERR}"
