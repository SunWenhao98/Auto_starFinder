#!/usr/bin/env bash
#SBATCH -J he_holdout
#SBATCH -o logs004_he_holdout/%A_%a.out
#SBATCH -e logs004_he_holdout/%A_%a.err
#SBATCH -p C64M256G
#SBATCH -N 1
#SBATCH -c 7
#SBATCH --time=01:00:00

set -euo pipefail
start_time=$(date +%s)

finish_duration() {
    local end_time
    end_time=$(date +%s)
    echo "End time: $(date '+%Y-%m-%d %H:%M:%S')"
    echo "运行时间: $((end_time - start_time)) seconds"
}

fail() {
    echo "STATUS: FAILED | SLURM_JOB_NAME=${SLURM_JOB_NAME:-N/A}"
    echo "Error: $*"
    finish_duration
    exit 1
}

show_help() {
    cat <<'USAGE'
Usage: bash 004_he_holdout.slurm [named options]
  --script_dir PATH
  --config_root PATH
  --profile VALUE
  --run_dir PATH
  --conda_sh [${HOME}/anaconda3/etc/profile.d/conda.sh]
  --env_root [${HOME}/anaconda3/envs]
  --plates ID1,ID2
  --offset [0]
  --source_cases VALUE
  --help
USAGE
}

# Defaults
SCRIPT_DIR=""
CONFIG_ROOT=""
PROFILE=""
RUN_DIR=""
CONDA_SH="${HOME}/anaconda3/etc/profile.d/conda.sh"
ENV_ROOT="${HOME}/anaconda3/envs"
PLATES=""
OFFSET="0"
SOURCE_CASES=""

# Named options
while [[ $# -gt 0 ]]; do
    case "$1" in
        --script_dir) SCRIPT_DIR="$2"; shift 2 ;;
        --config_root) CONFIG_ROOT="$2"; shift 2 ;;
        --profile) PROFILE="$2"; shift 2 ;;
        --run_dir) RUN_DIR="$2"; shift 2 ;;
        --conda_sh) CONDA_SH="$2"; shift 2 ;;
        --env_root) ENV_ROOT="$2"; shift 2 ;;
        --plates) PLATES="$2"; shift 2 ;;
        --offset) OFFSET="$2"; shift 2 ;;
        --source_cases) SOURCE_CASES="$2"; shift 2 ;;
        -h|--help) show_help; exit 0 ;;
        *) fail "Unknown option $1" ;;
    esac
done

# Resolve inputs and task
PROFILE_DIR="$CONFIG_ROOT/$PROFILE"
IFS=',' read -r -a IDS <<< "$PLATES"
TASK_ID=$(( SLURM_ARRAY_TASK_ID + OFFSET ))
PLATE="${IDS[TASK_ID-1]}"
RUNNER="$SCRIPT_DIR/heflow/molecules/holdout.py"
SOURCE_CASES="${SOURCE_CASES:-$RUN_DIR/cases}"
OUT_DIR="$RUN_DIR/holdout"
PANEL="$PROFILE_DIR/lineages.csv"

# Runtime context
echo "Start time:      $(date '+%Y-%m-%d %H:%M:%S')"
echo "Job:             $SLURM_JOB_ID | Node: $SLURM_JOB_NODELIST"
echo "CPUs:            $SLURM_CPUS_PER_TASK | MB per CPU: ${SLURM_MEM_PER_CPU:-N/A}"
echo "Runner:          $RUNNER"
echo "Profile:         $PROFILE_DIR"
echo "Conda:           $CONDA_SH"
echo "Environments:    $ENV_ROOT"
echo "Run:             $RUN_DIR"
echo "Plates:          $PLATES"
echo "Task / offset:   $SLURM_ARRAY_TASK_ID / $OFFSET"
echo "Selected key:    $PLATE"
echo "Markers:         $SOURCE_CASES"
echo "Panel:           $PANEL"
echo "Output:          $OUT_DIR"

# Environment
source "$CONDA_SH" || fail "Could not load Conda"
conda activate "$ENV_ROOT/ClusterMapV2" || fail "Could not activate ClusterMapV2"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

# Run and check endpoints
mkdir -p "$OUT_DIR"
export PYTHONPATH="$SCRIPT_DIR"
if ! python -u -B "$RUNNER" \
    --input_dir "$PROFILE_DIR" \
    --markers "$SOURCE_CASES" \
    --panel "$PANEL" \
    --plate "$PLATE" \
    --output_dir "$OUT_DIR"; then
    fail "Plate holdout failed"
fi
[[ -s "$OUT_DIR/$PLATE/counts.csv" && -s "$OUT_DIR/$PLATE.json" ]] || fail "Missing holdout result"
echo "STATUS: SUCCESS | SLURM_JOB_NAME=${SLURM_JOB_NAME:-N/A}"
finish_duration
