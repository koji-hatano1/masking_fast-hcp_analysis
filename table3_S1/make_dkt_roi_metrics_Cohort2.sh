#!/bin/bash

# Keep CSVs and logs beside this script, independent of the launch directory.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)" || exit 1
cd -- "$SCRIPT_DIR" || exit 1
command -v wb_command > /dev/null 2>&1 || {
    echo "wb_command not found" >&2; exit 1
}

# Extract unsmoothed mean thickness and MyelinMap_BC for each DKT region in Cohort 2.
# Use participant- and condition-specific labels.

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
# DKT ROI list
# =========================================================

DKT_ROIS="caudalanteriorcingulate caudalmiddlefrontal cuneus entorhinal fusiform inferiorparietal inferiortemporal isthmuscingulate lateraloccipital lateralorbitofrontal lingual medialorbitofrontal middletemporal parahippocampal paracentral parsopercularis parsorbitalis parstriangularis pericalcarine postcentral posteriorcingulate precentral precuneus rostralanteriorcingulate rostralmiddlefrontal superiorfrontal superiorparietal superiortemporal supramarginal transversetemporal insula"

# =========================================================
# Output
# =========================================================

OUT_CSV="all_subjects_dkt_roi_metrics_Cohort2.csv"

LOG_RUN="roi_metrics_Cohort2_run.log"
LOG_ERR="roi_metrics_Cohort2_error.log"

: > "$LOG_RUN"
: > "$LOG_ERR"

echo \
    "Subj,Condition,Hemi,ROI_Name,Thickness,Myelin_BC" \
    > "$OUT_CSV"

# =========================================================
# Logging
# =========================================================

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

# =========================================================
# Return the first matching metric file
# =========================================================

get_file() {

    local dir_32k="$1"
    local subj="$2"
    local hemi="$3"
    local metric="$4"
    local ext="$5"

    local f1="${dir_32k}/${subj}.${hemi}.${metric}.32k_fs_LR.${ext}.gii"

    local f2="${dir_32k}/${hemi}.${metric}.32k_fs_LR.${ext}.gii"

    if [[ -f "$f1" ]]; then

        echo "$f1"

    elif [[ -f "$f2" ]]; then

        echo "$f2"

    else

        echo ""

    fi
}

# =========================================================
# Return the mean metric value within an ROI
# =========================================================

calc_val() {

    local metric_file="$1"
    local roi_file="$2"
    local label="$3"

    if [[ ! -f "$metric_file" ]]; then

        log_err \
            "Missing metric file for ${label}: ${metric_file}"

        echo "NaN"

        return

    fi

    if [[ ! -f "$roi_file" ]]; then

        log_err \
            "Missing ROI file for ${label}: ${roi_file}"

        echo "NaN"

        return

    fi

    local value

    value=$(
        wb_command \
            -metric-stats \
            "$metric_file" \
            -reduce MEAN \
            -roi "$roi_file" \
            2>> "$LOG_ERR" |
            tr -d '\n\r '
    )

    if [[ -z "$value" ]]; then

        log_err \
            "Metric extraction returned empty value for ${label}: ${metric_file}"

        echo "NaN"

    else

        echo "$value"

    fi
}

# =========================================================
# Main processing
# =========================================================

log_run \
    "Started Cohort 2 DKT ROI metric extraction"

echo \
    ">>> Extracting Cohort 2 DKT ROI metrics using wb_command..."

for SUBJ in $SUBJ_LIST; do

    log_run \
        "Subject started: ${SUBJ}"

    for COND in "${CONDITIONS[@]}"; do

        ROOT="${ROOTS[$COND]}"

        DIR_32K="${ROOT}/${SUBJ}/MNINonLinear/fsaverage_LR32k"

        if [[ ! -d "$DIR_32K" ]]; then

            log_err \
                "Missing fsLR32k directory: ${SUBJ} | ${COND} | ${DIR_32K}"

            continue

        fi

        for HEMI in L R; do

            LABEL="${DIR_32K}/${SUBJ}.${HEMI}.aparc.DKTatlas.32k_fs_LR.label.gii"

            if [[ ! -f "$LABEL" ]]; then

                log_err \
                    "Missing DKT label file: ${SUBJ} | ${COND} | ${HEMI} | ${LABEL}"

                continue

            fi

            log_run \
                "Processing: ${SUBJ} | ${COND} | ${HEMI}"

            echo \
                "  Processing: ${SUBJ} | ${COND} | ${HEMI}"

            F_TH=$(
                get_file \
                    "$DIR_32K" \
                    "$SUBJ" \
                    "$HEMI" \
                    "thickness" \
                    "shape"
            )

            F_MYBC=$(
                get_file \
                    "$DIR_32K" \
                    "$SUBJ" \
                    "$HEMI" \
                    "MyelinMap_BC" \
                    "func"
            )

            if [[ -z "$F_TH" ]]; then

                log_err \
                    "Thickness file not found: ${SUBJ} | ${COND} | ${HEMI}"

            fi

            if [[ -z "$F_MYBC" ]]; then

                log_err \
                    "MyelinMap_BC file not found: ${SUBJ} | ${COND} | ${HEMI}"

            fi

            for NAME in $DKT_ROIS; do

                TMP_ROI="tmp_roi_${SUBJ}_${COND}_${HEMI}_${NAME}.shape.gii"

                wb_command \
                    -gifti-label-to-roi \
                    "$LABEL" \
                    "$TMP_ROI" \
                    -name "$NAME" \
                    > /dev/null \
                    2>> "$LOG_ERR"

                if [[ ! -f "$TMP_ROI" ]]; then

                    log_err \
                        "ROI extraction failed: ${SUBJ} | ${COND} | ${HEMI} | ${NAME}"

                    continue

                fi

                ROI_SUM=$(
                    wb_command \
                        -metric-stats \
                        "$TMP_ROI" \
                        -reduce SUM \
                        2>> "$LOG_ERR" |
                        tr -d '\n\r '
                )

                if [[ -z "$ROI_SUM" ]]; then

                    log_err \
                        "ROI size check failed: ${SUBJ} | ${COND} | ${HEMI} | ${NAME}"

                    rm -f "$TMP_ROI"

                    continue

                fi

                if awk \
                    -v x="$ROI_SUM" \
                    'BEGIN { exit !(x <= 0) }'
                then

                    log_err \
                        "Empty ROI: ${SUBJ} | ${COND} | ${HEMI} | ${NAME}"

                    rm -f "$TMP_ROI"

                    continue

                fi

                V_TH=$(
                    calc_val \
                        "$F_TH" \
                        "$TMP_ROI" \
                        "${SUBJ}|${COND}|${HEMI}|${NAME}|Thickness"
                )

                V_MYBC=$(
                    calc_val \
                        "$F_MYBC" \
                        "$TMP_ROI" \
                        "${SUBJ}|${COND}|${HEMI}|${NAME}|Myelin_BC"
                )

                if [[ "$V_TH" == "NaN" || "$V_MYBC" == "NaN" ]]; then

                    log_err \
                        "NaN value detected: ${SUBJ} | ${COND} | ${HEMI} | ${NAME} | Thickness=${V_TH} | Myelin_BC=${V_MYBC}"

                fi

                printf \
                    "%s,%s,%s,%s,%s,%s\n" \
                    "$SUBJ" \
                    "$COND" \
                    "$HEMI" \
                    "$NAME" \
                    "$V_TH" \
                    "$V_MYBC" \
                    >> "$OUT_CSV"

                rm -f "$TMP_ROI"

            done

        done

    done

done

# =========================================================
# Output verification
# =========================================================

DATA_ROWS=$(
    awk \
        'END { print NR - 1 }' \
        "$OUT_CSV"
)

EXPECTED_ROWS=3720

echo
echo "========================================================="
echo " Cohort 2 DKT ROI extraction summary"
echo "========================================================="

echo \
    "Data rows: ${DATA_ROWS}"

echo \
    "Expected rows: ${EXPECTED_ROWS}"

if [[ "$DATA_ROWS" -eq "$EXPECTED_ROWS" ]]; then

    echo \
        "Row-count check: PASS"

    log_run \
        "Row-count check PASS: ${DATA_ROWS}/${EXPECTED_ROWS}"

else

    echo \
        "Row-count check: WARNING"

    log_err \
        "Unexpected row count: ${DATA_ROWS}/${EXPECTED_ROWS}"

fi

log_run \
    "Finished Cohort 2 DKT ROI metric extraction"

echo
echo \
    "Finished! Data saved to ${OUT_CSV}"

echo \
    "Run log: ${LOG_RUN}"

echo \
    "Error log: ${LOG_ERR}"
