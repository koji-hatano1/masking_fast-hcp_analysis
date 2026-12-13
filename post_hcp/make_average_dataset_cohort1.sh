#!/bin/bash

set -e
# Run HCP MakeAverageDataset.sh separately for each Cohort 1 condition.

SUBJ_LIST="$(python3.10 "$(dirname -- "${BASH_SOURCE[0]}")/../subject_ids.py" C1)" || exit 1

CONDITIONS=("FS6" "FastSurfer" "LogStrip" "LogHybrid")

declare -A ROOTS
ROOTS=(
    ["FS6"]="/mnt/data/Cohort1/FS6"
    ["FastSurfer"]="/mnt/data/Cohort1/FastSurfer"
    ["LogStrip"]="/mnt/data/Cohort1/LogStrip"
    ["LogHybrid"]="/mnt/data/Cohort1/LogHybrid"
)

# HCP pipeline environment
EnvironmentScript="/home/monster/HCPpipelines/Examples/Scripts/SetUpHCPPipeline.sh"

# Registration naming
# NONE uses the standard HCP/MSMSulc outputs without an additional
# registration-name suffix in the filenames.
RegName="NONE"

# =========================================================
# Set up HCP pipeline environment
# =========================================================
if [ ! -f "${EnvironmentScript}" ]; then
    echo "ERROR: HCP environment script not found:"
    echo "  ${EnvironmentScript}"
    exit 1
fi

source "${EnvironmentScript}"

# Check required environment variables
if [ -z "${HCPPIPEDIR:-}" ]; then
    echo "ERROR: HCPPIPEDIR is not defined."
    exit 1
fi

if [ -z "${FSLDIR:-}" ]; then
    echo "ERROR: FSLDIR is not defined."
    exit 1
fi

if [ -z "${CARET7DIR:-}" ]; then
    echo "ERROR: CARET7DIR is not defined."
    exit 1
fi

# =========================================================
# HCP MakeAverageDataset settings
# =========================================================
SurfaceAtlasDIR="${HCPPIPEDIR}/global/templates/standard_mesh_atlases"
GrayordinatesSpaceDIR="${HCPPIPEDIR}/global/templates/91282_Greyordinates"

HighResMesh="164"
LowResMesh="32"

FreeSurferLabels="${HCPPIPEDIR}/global/config/FreeSurferAllLut.txt"

# Pregradient smoothing sigma used by MakeAverageDataset
Sigma="1"

VideenMaps="corrThickness thickness MyelinMap_BC SmoothedMyelinMap_BC"
GreyScaleMaps="sulc curvature"

if [ "${RegName}" = "NONE" ]; then
    DistortionMaps="ArealDistortion_MSMSulc EdgeDistortion_MSMSulc"
else
    DistortionMaps="NONE"
fi

GradientMaps="MyelinMap_BC SmoothedMyelinMap_BC corrThickness"
MultiMaps="NONE"
STDMaps="sulc curvature corrThickness thickness MyelinMap_BC"

# Convert subject and map lists to HCP @-delimited format
HCP_SUBJ_LIST=$(echo "${SUBJ_LIST}" | sed 's/ /@/g')
HCP_VIDEEN_MAPS=$(echo "${VideenMaps}" | sed 's/ /@/g')
HCP_GREYSCALE_MAPS=$(echo "${GreyScaleMaps}" | sed 's/ /@/g')
HCP_DISTORTION_MAPS=$(echo "${DistortionMaps}" | sed 's/ /@/g')
HCP_GRADIENT_MAPS=$(echo "${GradientMaps}" | sed 's/ /@/g')
HCP_STD_MAPS=$(echo "${STDMaps}" | sed 's/ /@/g')
HCP_MULTI_MAPS=$(echo "${MultiMaps}" | sed 's/ /@/g')

N_SUBJ=$(echo "${SUBJ_LIST}" | wc -w)

# =========================================================
# Main processing
# =========================================================
echo "========================================================="
echo "Starting HCP group-average generation for Cohort 1"
echo "Subjects: ${SUBJ_LIST}"
echo "N = ${N_SUBJ}"
echo "Conditions: ${CONDITIONS[*]}"
echo "HCPPIPEDIR: ${HCPPIPEDIR}"
echo "========================================================="

for CONDITION in "${CONDITIONS[@]}"; do

    StudyFolder="${ROOTS[$CONDITION]}"
    GroupAverageName="GroupAnalysis_n${N_SUBJ}"

    echo ""
    echo "========================================================="
    echo "Processing condition: ${CONDITION}"
    echo "StudyFolder: ${StudyFolder}"
    echo "GroupAverageName: ${GroupAverageName}"
    echo "========================================================="

    if [ ! -d "${StudyFolder}" ]; then
        echo "ERROR: StudyFolder does not exist:"
        echo "  ${StudyFolder}"
        exit 1
    fi

    # Check subject directories before starting
    for SUBJECT in ${SUBJ_LIST}; do
        if [ ! -d "${StudyFolder}/${SUBJECT}" ]; then
            echo "ERROR: Missing subject directory:"
            echo "  ${StudyFolder}/${SUBJECT}"
            exit 1
        fi
    done

    echo "Running MakeAverageDataset.sh for ${CONDITION}"

    "${HCPPIPEDIR}/global/scripts/captureoutput.sh" \
        "${HCPPIPEDIR}/Supplemental/MakeAverageDataset/MakeAverageDataset.sh" \
        --subject-list="${HCP_SUBJ_LIST}" \
        --study-folder="${StudyFolder}" \
        --group-average-name="${GroupAverageName}" \
        --surface-atlas-dir="${SurfaceAtlasDIR}" \
        --grayordinates-space-dir="${GrayordinatesSpaceDIR}" \
        --high-res-mesh="${HighResMesh}" \
        --low-res-meshes="${LowResMesh}" \
        --freesurfer-labels="${FreeSurferLabels}" \
        --sigma="${Sigma}" \
        --reg-name="${RegName}" \
        --videen-maps="${HCP_VIDEEN_MAPS}" \
        --greyscale-maps="${HCP_GREYSCALE_MAPS}" \
        --distortion-maps="${HCP_DISTORTION_MAPS}" \
        --gradient-maps="${HCP_GRADIENT_MAPS}" \
        --std-maps="${HCP_STD_MAPS}" \
        --multi-maps="${HCP_MULTI_MAPS}"

    echo ""
    echo "Finished ${CONDITION}"
    echo "Output:"
    echo "  ${StudyFolder}/${GroupAverageName}"

done

echo ""
echo "========================================================="
echo "Success! Group-average datasets were generated for all"
echo "Cohort 1 processing conditions."
echo "========================================================="
