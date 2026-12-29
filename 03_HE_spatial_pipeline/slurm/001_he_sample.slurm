#!/usr/bin/env bash
#SBATCH -J he_sample
#SBATCH -o logs001_he_sample/%A_%a.out
#SBATCH -e logs001_he_sample/%A_%a.err
#SBATCH -p C64M256G
#SBATCH -N 1
#SBATCH -c 7
#SBATCH --time=00:50:00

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
Usage: bash 001_he_sample.slurm [named options]
  --script_dir PATH
  --config_root PATH
  --profile VALUE
  --run_dir PATH
  --conda_sh [${HOME}/anaconda3/etc/profile.d/conda.sh]
  --env_root [${HOME}/anaconda3/envs]
  --samples ID1,ID2
  --offset [0]
  --through [evidence]
  --holdout_dir PATH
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
SAMPLES=""
OFFSET="0"
THROUGH="evidence"
HOLDOUT_DIR=""

# Named options
while [[ $# -gt 0 ]]; do
    case "$1" in
        --script_dir) SCRIPT_DIR="$2"; shift 2 ;;
        --config_root) CONFIG_ROOT="$2"; shift 2 ;;
        --profile) PROFILE="$2"; shift 2 ;;
        --run_dir) RUN_DIR="$2"; shift 2 ;;
        --conda_sh) CONDA_SH="$2"; shift 2 ;;
        --env_root) ENV_ROOT="$2"; shift 2 ;;
        --samples) SAMPLES="$2"; shift 2 ;;
        --offset) OFFSET="$2"; shift 2 ;;
        --through) THROUGH="$2"; shift 2 ;;
        --holdout_dir) HOLDOUT_DIR="$2"; shift 2 ;;
        -h|--help) show_help; exit 0 ;;
        *) fail "Unknown option $1" ;;
    esac
done

# Resolve inputs and task
PROFILE_DIR="$CONFIG_ROOT/$PROFILE"
IFS=',' read -r -a IDS <<< "$SAMPLES"
TASK_ID=$(( SLURM_ARRAY_TASK_ID + OFFSET ))
SAMPLE_ID="${IDS[TASK_ID-1]}"
RUNNER="$SCRIPT_DIR/run_sample.py"
CASE_DIR="$RUN_DIR/cases/$SAMPLE_ID"
HOLDOUT_DIR="${HOLDOUT_DIR:-$PROFILE_DIR/holdout}"

# Runtime context
echo "Start time:      $(date '+%Y-%m-%d %H:%M:%S')"
echo "Job:             $SLURM_JOB_ID | Node: $SLURM_JOB_NODELIST"
echo "CPUs:            $SLURM_CPUS_PER_TASK | MB per CPU: ${SLURM_MEM_PER_CPU:-N/A}"
echo "Runner:          $RUNNER"
echo "Profile:         $PROFILE_DIR"
echo "Conda:           $CONDA_SH"
echo "Environments:    $ENV_ROOT"
echo "Run:             $RUN_DIR"
echo "Samples:         $SAMPLES"
echo "Task / offset:   $SLURM_ARRAY_TASK_ID / $OFFSET"
echo "Selected key:    $SAMPLE_ID"
echo "Through:         $THROUGH"
echo "Holdout:         $HOLDOUT_DIR"
echo "Output:          $CASE_DIR"

# Environment
source "$CONDA_SH" || fail "Could not load Conda"
conda activate "$ENV_ROOT/ClusterMapV2" || fail "Could not activate ClusterMapV2"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

# Run and check endpoints
mkdir -p "$RUN_DIR/cases"
if ! python -u -B "$RUNNER" \
    --profile_dir "$PROFILE_DIR" \
    --sample_id "$SAMPLE_ID" \
    --output_dir "$CASE_DIR" \
    --env_root "$ENV_ROOT" \
    --through "$THROUGH" \
    --holdout_dir "$HOLDOUT_DIR"; then
    fail "Sample execution failed"
fi
case "$THROUGH" in
    registration)
        TERMINAL=fit
        if [[ -d "$CASE_DIR/adjusted" ]]; then
            TERMINAL=adjusted
        fi
        ;;
    evidence) TERMINAL=volume ;;
    release) TERMINAL=data ;;
    *) TERMINAL="$THROUGH" ;;
esac
[[ -s "$CASE_DIR/$TERMINAL/summary.json" ]] || fail "Missing $TERMINAL summary"
if [[ "$THROUGH" == release ]]; then
    [[ -s "$CASE_DIR/data/$SAMPLE_ID/niche.csv.gz" ]] || fail "Missing niche table"
fi
echo "STATUS: SUCCESS | SLURM_JOB_NAME=${SLURM_JOB_NAME:-N/A}"
finish_duration
