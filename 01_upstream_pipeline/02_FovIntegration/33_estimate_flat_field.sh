#!/bin/bash
#SBATCH -J estimate_flat_field
#SBATCH -o logs033_flat_field/%x_%A.out
#SBATCH -e logs033_flat_field/%x_%A.err
#SBATCH -p C64M256G
#SBATCH -N 1
#SBATCH -c 4
#SBATCH --time=08:00:00

set -euo pipefail

print_usage() {
    cat <<'USAGE'
Usage: 33_estimate_flat_field.sh --input_manifest PATH --output_dir PATH
    --script_dir PATH --conda_sh PATH [--pooling all|tissue] [--sigma PIXELS]
    [--slice_projection none|mean] [--slice_planes FIRST-LAST]

Input CSV columns: round,channel,source_tiff (--pooling tissue: also joint_summary)
Use ref, IF or seqE for round. Paths can be relative to the CSV directory.
The new output directory contains sensor-oriented TIFFs and profiles.csv.
--pooling tissue averages the tissue only, without the outer border of tile sides
that have no neighbour in the step 31 joint summary; list the tiles of the stitching
layout as source_tiff. A channel with too little tissue (sparse spots) falls back
to all with a WARNING. Default all averages every pixel of every FOV.
--sigma defaults to 64 for all and 4 for tissue.
--slice_projection mean also writes profiles from each FOV's mean over z
(column slice_profile_tif) for the z-slice and 3D mosaics of step 32;
--slice_planes limits that mean to these 1-based planes, e.g. 21-25.
Prepare logs033_flat_field in the submission directory before sbatch.
USAGE
}

finish() {
    local exit_code=$?
    local status="SUCCESS"
    if (( exit_code != 0 )); then
        status="FAILED"
    fi
    echo "结束时间: $(date '+%Y-%m-%d %H:%M:%S')"
    echo "运行时间: $(($(date +%s) - START_TIME)) seconds"
    echo "STATUS: ${status} | SLURM_JOB_NAME=${SLURM_JOB_NAME:-N/A}"
}

INPUT_MANIFEST=""
OUTPUT_DIR=""
SCRIPT_DIR=""
CONDA_SH=""
POOLING=""
SIGMA=""
SLICE_PROJECTION=""
SLICE_PLANES=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --input_manifest) INPUT_MANIFEST="$2"; shift 2 ;;
        --output_dir) OUTPUT_DIR="$2"; shift 2 ;;
        --script_dir) SCRIPT_DIR="$2"; shift 2 ;;
        --conda_sh) CONDA_SH="$2"; shift 2 ;;
        --pooling) POOLING="$2"; shift 2 ;;
        --sigma) SIGMA="$2"; shift 2 ;;
        --slice_projection) SLICE_PROJECTION="$2"; shift 2 ;;
        --slice_planes) SLICE_PLANES="$2"; shift 2 ;;
        -h|--help) print_usage; exit 0 ;;
        *) echo "Error: unknown parameter: $1" >&2; print_usage >&2; exit 1 ;;
    esac
done

START_TIME=$(date +%s)
trap finish EXIT
RUNNER="${SCRIPT_DIR}/p33_estimate_flat_field.py"
OPTIONS=()
if [[ -n "$POOLING" ]]; then
    OPTIONS+=(--pooling "$POOLING")
fi
if [[ -n "$SIGMA" ]]; then
    OPTIONS+=(--sigma "$SIGMA")
fi
if [[ -n "$SLICE_PROJECTION" ]]; then
    OPTIONS+=(--slice_projection "$SLICE_PROJECTION")
fi
if [[ -n "$SLICE_PLANES" ]]; then
    OPTIONS+=(--slice_planes "$SLICE_PLANES")
fi

echo "开始时间: $(date '+%Y-%m-%d %H:%M:%S')"
echo "Job ID:              ${SLURM_JOB_ID:-N/A}"
echo "Node:                ${SLURMD_NODENAME:-N/A}"
echo "CPUs per task:       ${SLURM_CPUS_PER_TASK:-N/A}"
echo "Memory per CPU (MB): ${SLURM_MEM_PER_CPU:-N/A}"
echo "Input manifest:      ${INPUT_MANIFEST}"
echo "Output directory:    ${OUTPUT_DIR}"
echo "Pooling:             ${POOLING:-runner default}"
echo "Gaussian sigma:      ${SIGMA:-runner default}"
echo "Slice projection:    ${SLICE_PROJECTION:-runner default}"
echo "Slice planes:        ${SLICE_PLANES:-all}"
echo "Runner:              ${RUNNER}"
echo "Environment:         ashlar (${CONDA_SH})"

source "$CONDA_SH"
set +u
conda activate ashlar
set -u

python -u "$RUNNER" \
    --input_manifest "$INPUT_MANIFEST" \
    --output_dir "$OUTPUT_DIR" \
    "${OPTIONS[@]}"

if [[ ! -s "${OUTPUT_DIR}/profiles.csv" ]]; then
    echo "Error: missing flat-field manifest: ${OUTPUT_DIR}/profiles.csv" >&2
    exit 1
fi
