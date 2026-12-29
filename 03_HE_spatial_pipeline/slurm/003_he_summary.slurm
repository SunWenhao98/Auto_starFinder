#!/usr/bin/env bash
#SBATCH -J he_summary
#SBATCH -o logs003_he_summary/%j.out
#SBATCH -e logs003_he_summary/%j.err
#SBATCH -p C64M256G
#SBATCH -N 1
#SBATCH -c 4
#SBATCH --time=00:20:00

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
Usage: bash 003_he_summary.slurm [named options]
  --script_dir PATH
  --config_root PATH
  --profile VALUE
  --run_dir PATH
  --conda_sh [${HOME}/anaconda3/etc/profile.d/conda.sh]
  --env_root [${HOME}/anaconda3/envs]
  --samples ID1,ID2
  --source [cases]
  --case_sources VALUE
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
SOURCE="cases"
CASE_SOURCES=""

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
        --source) SOURCE="$2"; shift 2 ;;
        --case_sources) CASE_SOURCES="$2"; shift 2 ;;
        -h|--help) show_help; exit 0 ;;
        *) fail "Unknown option $1" ;;
    esac
done

# Resolve inputs and task
PROFILE_DIR="$CONFIG_ROOT/$PROFILE"
IFS=',' read -r -a IDS <<< "$SAMPLES"
RUNNER="$SCRIPT_DIR/summarize_cohort.py"
OUT_DIR="$RUN_DIR/cohort"
INPUT_ARGS=(--cases_dir "$RUN_DIR/$SOURCE")
if [[ -n "$CASE_SOURCES" ]]; then
    INPUT_ARGS=(--case_sources "$CONFIG_ROOT/$CASE_SOURCES")
fi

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
echo "Source:          ${INPUT_ARGS[*]}"
echo "Output:          $OUT_DIR"

# Environment
source "$CONDA_SH" || fail "Could not load Conda"
conda activate "$ENV_ROOT/ClusterMapV2" || fail "Could not activate ClusterMapV2"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

# Run and check endpoints
if ! python -u -B "$RUNNER" \
    "${INPUT_ARGS[@]}" \
    --sample_ids "${IDS[@]}" \
    --output_dir "$OUT_DIR"; then
    fail "Cohort summary failed"
fi
[[ -s "$OUT_DIR/samples.csv" && -s "$OUT_DIR/regions.csv" && -s "$OUT_DIR/registration.csv" ]] || fail "Missing cohort tables"
echo "STATUS: SUCCESS | SLURM_JOB_NAME=${SLURM_JOB_NAME:-N/A}"
finish_duration
