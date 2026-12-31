#!/bin/bash
#SBATCH --job-name=val-psal
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --gpus=1
#SBATCH --constraint="a40|l40|l40s|a100|h200"
#SBATCH --time=1-00:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --signal=B:TERM@60
#SBATCH --array=0-12%13
#SBATCH --output=logs/val_%A_%a.out
#SBATCH --error=logs/val_%A_%a.out
#
# Multi-seed validation of top calibrated hits from manifest/validate_multiseed_pairs.tsv
# (default: 3 independent seeds x 3 diffusion samples = 9 models/pair).

set -uo pipefail

BUNDLE="${BUNDLE:-${SLURM_SUBMIT_DIR:-/gscratch/srlab/${USER}/cofold_klone}}"
cd "$BUNDLE" || { echo "cannot cd to $BUNDLE" >&2; exit 1; }
mkdir -p logs results/validation

NTASKS="${NTASKS:-13}"
SEEDS="${SEEDS:-101,202,303}"
SAMPLES="${SAMPLES:-3}"
STEPS="${STEPS:-200}"
export BOLTZ_MODEL="${BOLTZ_MODEL:-boltz2}"
export BOLTZ_CACHE="${BOLTZ_CACHE:-$BUNDLE/env/boltz_cache}"
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
export HF_HOME="$BUNDLE/env/hf"
export TORCH_HOME="$BUNDLE/env/torch"

if [ -f "$BUNDLE/env/ENV_PATH" ]; then
    ENV_PATH="$(cat "$BUNDLE/env/ENV_PATH")"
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

echo "=== $(date -Is) host=$(hostname) task=${SLURM_ARRAY_TASK_ID} job=${SLURM_ARRAY_JOB_ID} restart=${SLURM_RESTART_COUNT:-0} ==="
echo "gpu=$(nvidia-smi --query-gpu=name,memory.total,compute_cap --format=csv,noheader | head -1)"

"$PYTHON_BIN" scripts/validate_multiseed.py \
    --bundle "$BUNDLE" \
    --task-id "${SLURM_ARRAY_TASK_ID}" \
    --ntasks "${NTASKS}" \
    --seeds "${SEEDS}" \
    --samples "${SAMPLES}" \
    --steps "${STEPS}" \
    --boltz "${FOLD_CMD}" \
    --cache "${BOLTZ_CACHE}"
