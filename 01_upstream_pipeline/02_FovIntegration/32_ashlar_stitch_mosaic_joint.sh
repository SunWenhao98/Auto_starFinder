#!/bin/bash
#SBATCH -J ashlar_joint_mosaic
#SBATCH -o logs032_ashlar_joint_mosaic/%x_%A.out
#SBATCH -e logs032_ashlar_joint_mosaic/%x_%A.err
#SBATCH -p C64M512G
#SBATCH -N 1
#SBATCH -c 60
#SBATCH --time=24:00:00

set -euo pipefail

print_usage() {
    cat <<'USAGE'
Usage: 32_ashlar_stitch_mosaic_joint.sh --project_root PATH --project_name NAME --reg_dir_suffix NAME --stitching_workdir NAME --channel_mode MODE --input_config NAME [options]

Options:
  --channel_dir_prefix PREFIX
  --stitch_result_dirname NAME
  --output_prefix PREFIX
  --output_format FORMAT
  --rotate_images BOOL
  --make_3d BOOL
  --pixel_size_um FLOAT
  --slice_indices LIST
  --tile_transform_json NAME   joint summary: per-round transforms and shared canvas
  --flat_field_manifest PATH  CSV with round,channel,profile_tif and optional columns:
                              slice_profile_tif for z-slice and 3D outputs, border_pixels
                              for tile sides without a neighbour (step 33 --pooling tissue)
  --blend_rounding BOOL       round integer overlap values before assignment
  --zero_safe_blend BOOL      keep measured zeros as data while blending (rounded)
  --canvas_mode joint|ref|round
                              shared canvas (default), reference bounds, or current-round bounds
  --ref_channel_dir NAME       also stitch this reference-round channel dir ...
  --ref_input_config NAME      ... with this config; both empty = skip
  --seqe_channel_dir_prefix PREFIX  also export the three real seqE channels; empty = skip
  --seqe_input_config NAME     (default TileConfiguration.registered.round011.AshlarJoint.txt)
  --script_dir PATH
  --conda_sh PATH
  -h, --help
USAGE
}

print_slurm_info() {
    echo "Job ID:          $SLURM_JOB_ID"
    echo "Job Name:        $SLURM_JOB_NAME"
    echo "User:            $SLURM_JOB_USER"
    echo "Submit Host:     $SLURM_SUBMIT_HOST"
    echo "Submit Directory:$SLURM_SUBMIT_DIR"
    echo "Node List:       $SLURM_NODELIST"
    echo "Job Node:        $SLURMD_NODENAME"
    echo "Number of Nodes: $SLURM_JOB_NUM_NODES"
    echo "Partition:       $SLURM_JOB_PARTITION"
    echo "CPUs per task:   $SLURM_CPUS_PER_TASK"
    echo "Allocated CPUs:  $SLURM_JOB_CPUS_PER_NODE"
}

PROJECT_ROOT=""
PROJECT_NAME=""
REG_DIR_SUFFIX=""
SCRIPT_DIR=""
CONDA_SH=""
STITCHING_WORKDIR=""
CHANNEL_MODE=""
INPUT_CONFIG=""
CHANNEL_DIR_PREFIX="raw-"
STITCH_RESULT_DIRNAME="stitching_results"
OUTPUT_PREFIX="stitched"
OUTPUT_FORMAT="preserve"
ROTATE_IMAGES="false"
MAKE_3D="false"
PIXEL_SIZE_UM="0.142"
SLICE_INDICES=""
TILE_TRANSFORM_JSON=""
FLAT_FIELD_MANIFEST=""
BLEND_ROUNDING="false"
ZERO_SAFE_BLEND="false"
CANVAS_MODE="joint"
REF_CHANNEL_DIR=""
REF_INPUT_CONFIG=""
SEQE_CHANNEL_DIR_PREFIX=""
SEQE_INPUT_CONFIG="TileConfiguration.registered.round011.AshlarJoint.txt"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --project_root) PROJECT_ROOT="$2"; shift 2 ;;
        --project_name) PROJECT_NAME="$2"; shift 2 ;;
        --reg_dir_suffix) REG_DIR_SUFFIX="$2"; shift 2 ;;
        --script_dir) SCRIPT_DIR="$2"; shift 2 ;;
        --conda_sh) CONDA_SH="$2"; shift 2 ;;
        --stitching_workdir) STITCHING_WORKDIR="$2"; shift 2 ;;
        --channel_mode) CHANNEL_MODE="$2"; shift 2 ;;
        --input_config) INPUT_CONFIG="$2"; shift 2 ;;
        --channel_dir_prefix) CHANNEL_DIR_PREFIX="$2"; shift 2 ;;
        --stitch_result_dirname) STITCH_RESULT_DIRNAME="$2"; shift 2 ;;
        --output_prefix) OUTPUT_PREFIX="$2"; shift 2 ;;
        --output_format) OUTPUT_FORMAT="$2"; shift 2 ;;
        --rotate_images) ROTATE_IMAGES="$2"; shift 2 ;;
        --make_3d) MAKE_3D="$2"; shift 2 ;;
        --pixel_size_um) PIXEL_SIZE_UM="$2"; shift 2 ;;
        --slice_indices) SLICE_INDICES="$2"; shift 2 ;;
        --tile_transform_json) TILE_TRANSFORM_JSON="$2"; shift 2 ;;
        --flat_field_manifest) FLAT_FIELD_MANIFEST="$2"; shift 2 ;;
        --blend_rounding) BLEND_ROUNDING="$2"; shift 2 ;;
        --zero_safe_blend) ZERO_SAFE_BLEND="$2"; shift 2 ;;
        --canvas_mode) CANVAS_MODE="$2"; shift 2 ;;
        --ref_channel_dir) REF_CHANNEL_DIR="$2"; shift 2 ;;
        --ref_input_config) REF_INPUT_CONFIG="$2"; shift 2 ;;
        --seqe_channel_dir_prefix) SEQE_CHANNEL_DIR_PREFIX="$2"; shift 2 ;;
        --seqe_input_config) SEQE_INPUT_CONFIG="$2"; shift 2 ;;
        -h|--help) print_usage; exit 0 ;;
        *) echo "Error: unknown parameter: $1" >&2; print_usage >&2; exit 1 ;;
    esac
done

START_TIME=$(date +%s)
START_TIME_TEXT=$(date '+%Y-%m-%d %H:%M:%S')
FINAL_STATUS=""

finish() {
    local exit_code=$?
    local end_time
    local end_time_text
    local status
    end_time=$(date +%s)
    end_time_text=$(date '+%Y-%m-%d %H:%M:%S')
    if (( exit_code == 0 )); then
        status="${FINAL_STATUS:-SUCCESS}"
    else
        status="FAILED"
    fi
    echo "开始时间: ${START_TIME_TEXT}"
    echo "结束时间: ${end_time_text}"
    echo "运行时间: $((end_time - START_TIME)) seconds"
    echo "STATUS: ${status} | SLURM_JOB_NAME=${SLURM_JOB_NAME:-N/A}"
}
trap finish EXIT

PRIMARY_PROFILE_ROUND="IF"
case "$CHANNEL_MODE" in
    LeicaIF) CHANNEL_NAMES="561-CA9,488-CD144,647-CD31,DAPI" ;;
    OlympusIF) CHANNEL_NAMES="488-CD144,561-CA9,647-CD31,DAPI" ;;
    LeicaSeqE)
        CHANNEL_NAMES="647-GCnt,561-GTrb,DAPI"
        PRIMARY_PROFILE_ROUND="seqE"
        ;;
    LeicaIFIndependent) CHANNEL_NAMES="561-CA9,488-CD144,647-CD31" ;;
    OlympusIFIndependent) CHANNEL_NAMES="488-CD144,561-CA9,647-CD31" ;;
    LeicaSeqEIndependent)
        CHANNEL_NAMES="647-GCnt,561-GTrb"
        PRIMARY_PROFILE_ROUND="seqE"
        ;;
    *) echo "Error: unsupported --channel_mode: $CHANNEL_MODE" >&2; exit 1 ;;
esac
REGISTRATION_FOLDER="02_registration${REG_DIR_SUFFIX}"
REG_ROOT="${PROJECT_ROOT}/${PROJECT_NAME}/${REGISTRATION_FOLDER}"
WORK_DIR="${REG_ROOT}/${STITCHING_WORKDIR}"
INPUT_CONFIG_FILE="${WORK_DIR}/${INPUT_CONFIG}"
STITCH_RESULT_DIR="${WORK_DIR}/${STITCH_RESULT_DIRNAME}"
if [[ -n "$FLAT_FIELD_MANIFEST" && "$FLAT_FIELD_MANIFEST" != /* ]]; then
    FLAT_FIELD_MANIFEST="${WORK_DIR}/${FLAT_FIELD_MANIFEST}"
fi
print_slurm_info
echo "[PARAM] PROJECT_ROOT=${PROJECT_ROOT}"
echo "[PARAM] PROJECT_NAME=${PROJECT_NAME}"
echo "[PARAM] STITCHING_WORKDIR=${STITCHING_WORKDIR}"
echo "[PARAM] CHANNEL_MODE=${CHANNEL_MODE}"
echo "[PARAM] CHANNEL_NAMES=${CHANNEL_NAMES}"
echo "[PARAM] INPUT_CONFIG=${INPUT_CONFIG}"
echo "[PARAM] CHANNEL_DIR_PREFIX=${CHANNEL_DIR_PREFIX}"
echo "[PARAM] STITCH_RESULT_DIRNAME=${STITCH_RESULT_DIRNAME}"
echo "[PARAM] OUTPUT_PREFIX=${OUTPUT_PREFIX}"
echo "[PARAM] OUTPUT_FORMAT=${OUTPUT_FORMAT}"
echo "[PARAM] ROTATE_IMAGES=${ROTATE_IMAGES}"
echo "[PARAM] MAKE_3D=${MAKE_3D}"
echo "[PARAM] PIXEL_SIZE_UM=${PIXEL_SIZE_UM}"
echo "[PARAM] SLICE_INDICES=${SLICE_INDICES}"
echo "[PARAM] TILE_TRANSFORM_JSON=${TILE_TRANSFORM_JSON}"
echo "[PARAM] FLAT_FIELD_MANIFEST=${FLAT_FIELD_MANIFEST}"
echo "[PARAM] BLEND_ROUNDING=${BLEND_ROUNDING}"
echo "[PARAM] ZERO_SAFE_BLEND=${ZERO_SAFE_BLEND}"
echo "[PARAM] CANVAS_MODE=${CANVAS_MODE}"
echo "[PARAM] REF_CHANNEL_DIR=${REF_CHANNEL_DIR}"
echo "[PARAM] REF_INPUT_CONFIG=${REF_INPUT_CONFIG}"
echo "[PARAM] SEQE_CHANNEL_DIR_PREFIX=${SEQE_CHANNEL_DIR_PREFIX}"
echo "[PARAM] SEQE_INPUT_CONFIG=${SEQE_INPUT_CONFIG}"

PY_SCRIPT="${SCRIPT_DIR}/p32_ashlar_stitch_mosaic_joint.py"

echo "[PATH] REG_ROOT=${REG_ROOT}"
echo "[PATH] WORK_DIR=${WORK_DIR}"
echo "[PATH] INPUT_CONFIG_FILE=${INPUT_CONFIG_FILE}"
echo "[PATH] STITCH_RESULT_DIR=${STITCH_RESULT_DIR}"
echo "[PATH] SCRIPT_DIR=${SCRIPT_DIR}"
echo "[PATH] CONDA_SH=${CONDA_SH}"
echo "[PATH] PY_SCRIPT=${PY_SCRIPT}"
TRANSFORM_ARGS=()
if [[ -n "$TILE_TRANSFORM_JSON" ]]; then
    TRANSFORM_ARGS=(--tile_transform_json "${WORK_DIR}/${TILE_TRANSFORM_JSON}")
fi
MOSAIC_ARGS=()
if [[ "$CANVAS_MODE" != "joint" ]]; then
    MOSAIC_ARGS+=(--canvas_mode "$CANVAS_MODE")
fi
if [[ "$CANVAS_MODE" == "ref" && -n "$REF_INPUT_CONFIG" ]]; then
    MOSAIC_ARGS+=(--ref_canvas_config "${WORK_DIR}/${REF_INPUT_CONFIG}")
fi
if [[ "$BLEND_ROUNDING" == "true" ]]; then
    MOSAIC_ARGS+=(--blend_rounding)
fi
if [[ "$ZERO_SAFE_BLEND" == "true" ]]; then
    MOSAIC_ARGS+=(--zero_safe_blend)
fi
if [[ "$ROTATE_IMAGES" == "true" ]]; then
    MOSAIC_ARGS+=(--rotate90)
fi
source "$CONDA_SH"
set +u
conda activate ashlar
set -u

# Load the round and channel assignments once for all outputs of this job.
# An empty or missing slice_profile_tif keeps z-slice and 3D outputs on profile_tif;
# an empty or missing border_pixels applies the profiles to every tile as they are.
declare -A PROFILES=()
declare -A PROFILE_BORDERS=()
declare -A SLICE_PROFILES=()
if [[ -n "$FLAT_FIELD_MANIFEST" ]]; then
    PROFILE_ROWS=$(python - "$FLAT_FIELD_MANIFEST" <<'PYTHON'
import csv
from pathlib import Path
import sys

manifest = Path(sys.argv[1])
with manifest.open(newline="", encoding="utf-8") as handle:
    assignments = {}
    for row in csv.DictReader(handle):
        key = f"{row['round']}/{row['channel']}"
        if key in assignments:
            raise ValueError(f"Duplicate flat-field assignment: {key}")
        slice_profile = (row.get('slice_profile_tif') or '').strip()
        # The slice profile goes last: read drops an empty field between two tabs.
        assignments[key] = (
            manifest.parent / row['profile_tif'],
            int(row.get('border_pixels') or 0),
            manifest.parent / slice_profile if slice_profile else '',
        )
    for key, (path, border, slice_path) in assignments.items():
        print(key, path, border, slice_path, sep="\t")
PYTHON
    )
    if [[ -n "$PROFILE_ROWS" ]]; then
        while IFS=$'\t' read -r key profile_tif border_pixels slice_profile_tif; do
            PROFILES["$key"]="$profile_tif"
            PROFILE_BORDERS["$key"]="$border_pixels"
            SLICE_PROFILES["$key"]="$slice_profile_tif"
        done <<< "$PROFILE_ROWS"
    fi
fi

run_mosaic() {
    local role="$1" channel="$2"
    shift 2
    local profile="${PROFILES[$role/$channel]:-}"
    local slice_profile="${SLICE_PROFILES[$role/$channel]:-}"
    local border="${PROFILE_BORDERS[$role/$channel]:-0}"
    local -a flat_args=()
    if [[ -n "$profile" ]]; then
        echo "[FLAT_FIELD] ${role}/${channel}=${profile}"
        flat_args=(--flat_field "$profile")
    fi
    if [[ -n "$slice_profile" ]]; then
        echo "[SLICE_FLAT_FIELD] ${role}/${channel}=${slice_profile}"
        flat_args+=(--slice_flat_field "$slice_profile")
    fi
    if (( border > 0 )); then
        flat_args+=(--flat_field_border "$border")
    fi
    python -u "$PY_SCRIPT" "$@" "${MOSAIC_ARGS[@]}" "${flat_args[@]}"
}

if [[ -n "$REF_CHANNEL_DIR" ]]; then
    REF_CHANNEL_NAME="${REF_CHANNEL_DIR##*/}"
    REF_OUTPUT_PREFIX="${STITCH_RESULT_DIR}/${OUTPUT_PREFIX}_${REF_CHANNEL_NAME#raw-}"
    PY_ARGS=(
        --input_dir "${WORK_DIR}/${REF_CHANNEL_DIR}"
        --config_file "${WORK_DIR}/${REF_INPUT_CONFIG}"
        --output_image_prefix "$REF_OUTPUT_PREFIX"
        --output_format "$OUTPUT_FORMAT"
        --make_3d "$MAKE_3D"
        --pixel_size_um "$PIXEL_SIZE_UM"
        --slice_indices "$SLICE_INDICES"
        --round_name ref
        "${TRANSFORM_ARGS[@]}"
    )
    run_mosaic ref "${REF_CHANNEL_NAME#raw-}" "${PY_ARGS[@]}"
    [[ -s "${REF_OUTPUT_PREFIX}_2d.ome.tif" ]] || { echo "Error: stitched 2D output missing or empty: ${REF_OUTPUT_PREFIX}_2d.ome.tif" >&2; exit 1; }
fi

IFS=',' read -r -a CHANNEL_ARRAY <<< "$CHANNEL_NAMES"
for CHANNEL_NAME in "${CHANNEL_ARRAY[@]}"; do
    CHANNEL_NAME="${CHANNEL_NAME//[[:space:]]/}"
    [[ -n "$CHANNEL_NAME" ]] || continue
    INPUT_DIR="${WORK_DIR}/${CHANNEL_DIR_PREFIX}${CHANNEL_NAME}"
    OUTPUT_IMAGE_PREFIX="${STITCH_RESULT_DIR}/${OUTPUT_PREFIX}_${CHANNEL_NAME}"
    OUTPUT_2D_FILE="${OUTPUT_IMAGE_PREFIX}_2d.ome.tif"
    PY_ARGS=(
        --input_dir "$INPUT_DIR"
        --config_file "$INPUT_CONFIG_FILE"
        --output_image_prefix "$OUTPUT_IMAGE_PREFIX"
        --output_format "$OUTPUT_FORMAT"
        --make_3d "$MAKE_3D"
        --pixel_size_um "$PIXEL_SIZE_UM"
        --slice_indices "$SLICE_INDICES"
        --round_name IF
        "${TRANSFORM_ARGS[@]}"
    )
    run_mosaic "$PRIMARY_PROFILE_ROUND" "$CHANNEL_NAME" "${PY_ARGS[@]}"
    [[ -s "$OUTPUT_2D_FILE" ]] || { echo "Error: stitched 2D output missing or empty: $OUTPUT_2D_FILE" >&2; exit 1; }
done

if [[ -n "$SEQE_CHANNEL_DIR_PREFIX" ]]; then
    for CHANNEL_NAME in 647-GCnt 561-GTrb DAPI; do
        INPUT_DIR="${WORK_DIR}/${SEQE_CHANNEL_DIR_PREFIX}${CHANNEL_NAME}"
        OUTPUT_IMAGE_PREFIX="${STITCH_RESULT_DIR}/${OUTPUT_PREFIX}_seqE_${CHANNEL_NAME}"
        PY_ARGS=(
            --input_dir "$INPUT_DIR"
            --config_file "${WORK_DIR}/${SEQE_INPUT_CONFIG}"
            --output_image_prefix "$OUTPUT_IMAGE_PREFIX"
            --output_format "$OUTPUT_FORMAT"
            --make_3d "$MAKE_3D"
            --pixel_size_um "$PIXEL_SIZE_UM"
            --slice_indices "$SLICE_INDICES"
            --round_name seqE
            "${TRANSFORM_ARGS[@]}"
        )
        run_mosaic seqE "$CHANNEL_NAME" "${PY_ARGS[@]}"
        [[ -s "${OUTPUT_IMAGE_PREFIX}_2d.ome.tif" ]] || { echo "Error: stitched 2D output missing or empty: ${OUTPUT_IMAGE_PREFIX}_2d.ome.tif" >&2; exit 1; }
    done
fi
