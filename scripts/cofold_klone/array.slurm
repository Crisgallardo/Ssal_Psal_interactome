#!/bin/bash
#SBATCH --job-name=cofold-psal
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --gpus=1
#SBATCH --constraint="a40|l40|l40s|a100|h200"
#SBATCH --time=5-00:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --signal=B:TERM@60
#SBATCH --array=0-199%40
#SBATCH --output=logs/cofold_%A_%a.out
#SBATCH --error=logs/cofold_%A_%a.out
#
# UW Hyak Klone checkpoint queue notes:
#   * GPU jobs on ckpt-all are automatically requeued every 8-9 h, and sooner
#     if an owner reclaims the node. --time is the cumulative campaign budget,
#     not a per-segment walltime. --open-mode=append preserves logs across
#     requeues.
#   * --requeue restarts a task from the top. run_block.py's skip-if-done logic
#     and SIGTERM salvage handler make requeues safe.
#   * --constraint keeps tasks on 40-141 GB SM>=8.0 cards (Ampere/Ada/Hopper),
#     which fit ~2,000-token complexes AND run Boltz-2 cuequivariance CUDA
#     kernels natively (Turing 2080 Ti / Titan / RTX6k are excluded).
#     Verify feature names on Klone with:
#       sinfo -p ckpt-all -o "%10N %10t %16G %f" | grep -v "(null)"
#   * If your default account hits AssocGrpCpuLimit in squeue, submit under
#     another account:  sbatch -A <other_account> scripts/array.slurm

set -uo pipefail

# SLURM copies this script to a node-local spool dir, so $(dirname "$0") is
# /var/spool/slurmd. Anchor on SLURM_SUBMIT_DIR (submit from the bundle root).
BUNDLE="${BUNDLE:-${SLURM_SUBMIT_DIR:-/gscratch/srlab/${USER}/cofold_klone}}"
cd "$BUNDLE" || { echo "cannot cd to $BUNDLE" >&2; exit 1; }
mkdir -p logs results

NTASKS="${NTASKS:-200}"
BATCH="${BATCH:-6}"
LARGE_BATCH="${LARGE_BATCH:-2}"
LARGE_TOKENS="${LARGE_TOKENS:-1200}"
export SAMPLES="${SAMPLES:-1}"     # 1 for screening; re-run top hits with 3+
export STEPS="${STEPS:-200}"
export BOLTZ_MODEL="${BOLTZ_MODEL:-boltz2}"

export BOLTZ_CACHE="${BOLTZ_CACHE:-$BUNDLE/env/boltz_cache}"
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
export HF_HOME="$BUNDLE/env/hf"
export TORCH_HOME="$BUNDLE/env/torch"

# Invoke the environment by ABSOLUTE PATH — avoids needing `module load conda`
# or ~/.bashrc conda hooks inside non-interactive batch prologues.
if [ -f "$BUNDLE/env/ENV_PATH" ]; then
    ENV_PATH="$(cat "$BUNDLE/env/ENV_PATH")"
    [ -x "$ENV_PATH/bin/python" ] || { echo "missing $ENV_PATH/bin/python" >&2; exit 1; }
    [ -x "$ENV_PATH/bin/boltz" ]  || { echo "missing $ENV_PATH/bin/boltz" >&2; exit 1; }
    export PATH="$ENV_PATH/bin:$PATH"
    PYTHON_BIN="$ENV_PATH/bin/python"
    FOLD_CMD="$ENV_PATH/bin/boltz"
elif [ -f "$BUNDLE/env/fold.sif" ]; then
    module load apptainer 2>/dev/null || true
    PYTHON_BIN="$(command -v python3)"
    FOLD_CMD="apptainer exec --nv -B $BUNDLE -B /gscratch -B $TMPDIR $BUNDLE/env/fold.sif boltz"
else
    echo "No environment found. Run scripts/00_setup.sh on a login node first." >&2
    exit 1
fi

# Banner proves the task started cleanly after prologue.
echo "=== $(date -Is) host=$(hostname) task=${SLURM_ARRAY_TASK_ID} job=${SLURM_ARRAY_JOB_ID} restart=${SLURM_RESTART_COUNT:-0} ==="
echo "gpu=$(nvidia-smi --query-gpu=name,memory.total,compute_cap --format=csv,noheader | head -1)"
echo "bundle=$BUNDLE  batch=$BATCH  large_batch=$LARGE_BATCH (>$LARGE_TOKENS tok)  ntasks=$NTASKS  samples=$SAMPLES"

"$PYTHON_BIN" scripts/run_block.py \
    --bundle "$BUNDLE" \
    --task-id "${SLURM_ARRAY_TASK_ID}" \
    --ntasks "${NTASKS}" \
    --batch "${BATCH}" \
    --large-batch "${LARGE_BATCH}" \
    --large-tokens "${LARGE_TOKENS}" \
    --boltz "${FOLD_CMD}" \
    --cache "${BOLTZ_CACHE}"
