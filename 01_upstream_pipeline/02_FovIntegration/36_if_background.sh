#!/bin/bash
#SBATCH -J if_background
#SBATCH -o logs036_if_background/%x_%A.out
#SBATCH -e logs036_if_background/%x_%A.err
#SBATCH -p C64M512G
#SBATCH -N 1
#SBATCH -c 60
#SBATCH --time=24:00:00

set -euo pipefail

print_usage() {
    cat <<'USAGE'
Usage: 36_if_background.sh --project_root PATH --project_name NAME --reg_dir_suffix NAME --stitching_workdir NAME --tile_transform_json NAME --mosaic_prefix PREFIX [options]

IF background removal of one sample (561-CA9, 488-CD144, 647-CD31): every voxel keeps its raw value or becomes 0.
Needs the joint stitching of steps 31, 33 (--slice_projection mean) and 32 (--zero_safe_blend true, z slice --slice_index),
and the same flat field list as step 32.
Takes a whole node; a stopped job can be submitted again and continues with the fields that are missing.

Options:
  --flat_field_manifest PATH   flat field list given to step 32 (profiles.csv of step 33); empty = profiles without a border
  --output_root DIR            results go to DIR/NAME; empty = <stitching workdir>/if_background
  --output_prefix PREFIX       (default project_name)
  --channel_dir_prefix PREFIX  (default IF/raw-)
  --input_config NAME          (default TileConfiguration.registered.IF.AshlarJoint.txt)
  --stitch_result_dirname NAME (default stitching_results)
  --canvas_mode joint|ref|round   same canvas as step 32 (default joint)
  --slice_index INT            slice to stitch, counted from 1 (default 23)
  --margin_px INT              margin taken from the neighbouring fields (default 512)
  --pixel_size_um FLOAT        (default 0.142)
  --settings_json FILE         read-only settings for this sample; default: bundled settings or automatic calibration
  --recalibrate BOOL           ignore input settings, measure in a new output folder (default false)
  --positions "N N ..."        only these fields, no mosaics (to look at a sample first)
  --script_dir PATH
  --conda_sh PATH
  -h, --help
USAGE
}

PROJECT_ROOT=""
PROJECT_NAME=""
REG_DIR_SUFFIX=""
STITCHING_WORKDIR=""
TILE_TRANSFORM_JSON=""
MOSAIC_PREFIX=""
FLAT_FIELD_MANIFEST=""
OUTPUT_ROOT=""
OUTPUT_PREFIX=""
CHANNEL_DIR_PREFIX="IF/raw-"
INPUT_CONFIG="TileConfiguration.registered.IF.AshlarJoint.txt"
STITCH_RESULT_DIRNAME="stitching_results"
CANVAS_MODE="joint"
SLICE_INDEX="23"
MARGIN_PX="512"
PIXEL_SIZE_UM="0.142"
SETTINGS_JSON=""
RECALIBRATE="false"
POSITIONS=""
SCRIPT_DIR=""
CONDA_SH=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --project_root) PROJECT_ROOT="$2"; shift 2 ;;
        --project_name) PROJECT_NAME="$2"; shift 2 ;;
        --reg_dir_suffix) REG_DIR_SUFFIX="$2"; shift 2 ;;
        --stitching_workdir) STITCHING_WORKDIR="$2"; shift 2 ;;
        --tile_transform_json) TILE_TRANSFORM_JSON="$2"; shift 2 ;;
        --mosaic_prefix) MOSAIC_PREFIX="$2"; shift 2 ;;
        --flat_field_manifest) FLAT_FIELD_MANIFEST="$2"; shift 2 ;;
        --output_root) OUTPUT_ROOT="$2"; shift 2 ;;
        --output_prefix) OUTPUT_PREFIX="$2"; shift 2 ;;
        --channel_dir_prefix) CHANNEL_DIR_PREFIX="$2"; shift 2 ;;
        --input_config) INPUT_CONFIG="$2"; shift 2 ;;
        --stitch_result_dirname) STITCH_RESULT_DIRNAME="$2"; shift 2 ;;
        --canvas_mode) CANVAS_MODE="$2"; shift 2 ;;
        --slice_index) SLICE_INDEX="$2"; shift 2 ;;
        --margin_px) MARGIN_PX="$2"; shift 2 ;;
        --pixel_size_um) PIXEL_SIZE_UM="$2"; shift 2 ;;
        --settings_json) SETTINGS_JSON="$2"; shift 2 ;;
        --recalibrate) RECALIBRATE="$2"; shift 2 ;;
        --positions) POSITIONS="$2"; shift 2 ;;
        --script_dir) SCRIPT_DIR="$2"; shift 2 ;;
        --conda_sh) CONDA_SH="$2"; shift 2 ;;
        -h|--help) print_usage; exit 0 ;;
        *) echo "Error: unknown parameter: $1" >&2; print_usage >&2; exit 1 ;;
    esac
done

START_TIME=$(date +%s)
START_TIME_TEXT=$(date '+%Y-%m-%d %H:%M:%S')

finish() {
    local exit_code=$?
    local end_time
    local status="FAILED"
    end_time=$(date +%s)
    if (( exit_code == 0 )); then
        status="SUCCESS"
    fi
    echo "开始时间: ${START_TIME_TEXT}"
    echo "结束时间: $(date '+%Y-%m-%d %H:%M:%S')"
    echo "运行时间: $((end_time - START_TIME)) seconds"
    echo "STATUS: ${status} | SLURM_JOB_NAME=${SLURM_JOB_NAME:-N/A}"
}
trap finish EXIT

WORK_DIR="${PROJECT_ROOT}/${PROJECT_NAME}/02_registration${REG_DIR_SUFFIX}/${STITCHING_WORKDIR}"
OUTPUT_DIR="${WORK_DIR}/if_background"
if [[ -n "$OUTPUT_ROOT" ]]; then
    OUTPUT_DIR="${OUTPUT_ROOT}/${PROJECT_NAME}"
fi
OUTPUT_PREFIX="${OUTPUT_PREFIX:-$PROJECT_NAME}"
if [[ -n "$FLAT_FIELD_MANIFEST" && "$FLAT_FIELD_MANIFEST" != /* ]]; then
    FLAT_FIELD_MANIFEST="${WORK_DIR}/${FLAT_FIELD_MANIFEST}"
fi
PY_SCRIPT="${SCRIPT_DIR}/p36_if_background.py"

echo "Job ID:          ${SLURM_JOB_ID:-N/A}"
echo "Job Node:        ${SLURMD_NODENAME:-N/A}"
echo "Partition:       ${SLURM_JOB_PARTITION:-N/A}"
echo "CPUs per task:   ${SLURM_CPUS_PER_TASK:-N/A}"
echo "[PARAM] PROJECT_NAME=${PROJECT_NAME}"
echo "[PARAM] CHANNEL_DIR_PREFIX=${CHANNEL_DIR_PREFIX}"
echo "[PARAM] INPUT_CONFIG=${INPUT_CONFIG}"
echo "[PARAM] TILE_TRANSFORM_JSON=${TILE_TRANSFORM_JSON}"
echo "[PARAM] STITCH_RESULT_DIRNAME=${STITCH_RESULT_DIRNAME}"
echo "[PARAM] MOSAIC_PREFIX=${MOSAIC_PREFIX}"
echo "[PARAM] FLAT_FIELD_MANIFEST=${FLAT_FIELD_MANIFEST}"
echo "[PARAM] OUTPUT_PREFIX=${OUTPUT_PREFIX}"
echo "[PARAM] CANVAS_MODE=${CANVAS_MODE}"
echo "[PARAM] SLICE_INDEX=${SLICE_INDEX}"
echo "[PARAM] MARGIN_PX=${MARGIN_PX}"
echo "[PARAM] PIXEL_SIZE_UM=${PIXEL_SIZE_UM}"
echo "[PARAM] SETTINGS_JSON=${SETTINGS_JSON}"
echo "[PARAM] RECALIBRATE=${RECALIBRATE}"
echo "[PARAM] POSITIONS=${POSITIONS}"
echo "[PATH] WORK_DIR=${WORK_DIR}"
echo "[PATH] OUTPUT_DIR=${OUTPUT_DIR}"
echo "[PATH] SCRIPT_DIR=${SCRIPT_DIR}"
echo "[PATH] CONDA_SH=${CONDA_SH}"
echo "[PATH] PY_SCRIPT=${PY_SCRIPT}"

PY_ARGS=(
    --sample "$PROJECT_NAME"
    --work_dir "$WORK_DIR"
    --output_dir "$OUTPUT_DIR"
    --channel_dir_prefix "$CHANNEL_DIR_PREFIX"
    --input_config "$INPUT_CONFIG"
    --tile_transform_json "$TILE_TRANSFORM_JSON"
    --stitch_result_dirname "$STITCH_RESULT_DIRNAME"
    --mosaic_prefix "$MOSAIC_PREFIX"
    --output_prefix "$OUTPUT_PREFIX"
    --canvas_mode "$CANVAS_MODE"
    --slice_index "$SLICE_INDEX"
    --margin_px "$MARGIN_PX"
    --pixel_size_um "$PIXEL_SIZE_UM"
)
if [[ -n "$FLAT_FIELD_MANIFEST" ]]; then
    PY_ARGS+=(--flat_field_manifest "$FLAT_FIELD_MANIFEST")
fi
if [[ -n "$SETTINGS_JSON" ]]; then
    PY_ARGS+=(--settings_json "$SETTINGS_JSON")
fi
if [[ "${RECALIBRATE,,}" == "true" ]]; then
    PY_ARGS+=(--recalibrate)
fi
if [[ -n "$POSITIONS" ]]; then
    read -r -a POSITION_LIST <<< "$POSITIONS"
    PY_ARGS+=(--positions "${POSITION_LIST[@]}")
fi

source "$CONDA_SH"
set +u
conda activate ashlar
set -u
python -u "$PY_SCRIPT" "${PY_ARGS[@]}"

if [[ -n "$POSITIONS" ]]; then
    exit 0
fi
SLICE_TAG=$(printf 'z%03d' "$SLICE_INDEX")
for marker in 561-CA9 488-CD144 647-CD31; do
    for path in "${OUTPUT_DIR}/${OUTPUT_PREFIX}_${marker}_nobg_2d.ome.tif" "${OUTPUT_DIR}/${OUTPUT_PREFIX}_${marker}_nobg_${SLICE_TAG}_2d.ome.tif"; do
        [[ -s "$path" ]] || { echo "Error: output missing or empty: $path" >&2; exit 1; }
    done
done
