#!/usr/bin/env bash
# Run this ON A KLONE LOGIN NODE, once, from the bundle root.
#
#   cd /gscratch/<lab>/<user>/cofold_klone && bash scripts/00_setup.sh
#
# Login node, not a compute node, because this needs outbound internet: conda
# solving, pip, and ~12 GB of Boltz-2 weights + CCD dictionary. ckpt compute
# nodes have no outbound route, so a first `boltz predict` there would hang or
# die.
#
# It does no real computation. Login nodes are cgroup-throttled and shared —
# run the GPU smoke test in an interactive `salloc` session instead.

set -euo pipefail

BUNDLE="${1:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
cd "$BUNDLE"

# --- Keep everything off /mmfs1/home ----------------------------------------
# The home quota on Hyak Klone is 10 GB. Put conda envs, package caches, pip
# cache, TMPDIR, and Boltz weights on /gscratch.
GS="$(dirname "$BUNDLE")"
export CONDA_ENVS_DIRS="$GS/conda/envs"
export CONDA_PKGS_DIRS="$GS/conda/pkgs"
export PIP_CACHE_DIR="$GS/pipcache"
export TMPDIR="$GS/tmp"
mkdir -p "$CONDA_ENVS_DIRS" "$CONDA_PKGS_DIRS" "$PIP_CACHE_DIR" "$TMPDIR"
export HF_HOME="$BUNDLE/env/hf"
export TORCH_HOME="$BUNDLE/env/torch"
export BOLTZ_CACHE="$BUNDLE/env/boltz_cache"
mkdir -p "$HF_HOME" "$TORCH_HOME" "$BOLTZ_CACHE" "$BUNDLE/logs"

ENV_PATH="$CONDA_ENVS_DIRS/boltz-cofold"

echo "bundle:   $BUNDLE"
echo "env path: $ENV_PATH"
echo "weights:  $BOLTZ_CACHE"
echo

# --- Conda environment ------------------------------------------------------
# UW Hyak Klone provides `module load conda`.
if ! command -v conda >/dev/null 2>&1; then
    module load conda 2>/dev/null || module load miniconda3 2>/dev/null || module load anaconda3 2>/dev/null || true
fi
command -v conda >/dev/null 2>&1 || {
    echo "conda not found. Run: module avail 2>&1 | grep -i conda" >&2; exit 1; }
source "$(conda info --base)/etc/profile.d/conda.sh"

# Verify real imports + boltz binary rather than merely checking directory existence.
env_ok() {
    [ -x "$ENV_PATH/bin/python" ] && \
    [ -x "$ENV_PATH/bin/boltz" ] && \
    "$ENV_PATH/bin/python" -c "import torch, boltz; from cuequivariance_torch.primitives.triangle import triangle_multiplicative_update" >/dev/null 2>&1
}

if env_ok; then
    echo "existing environment imports torch+boltz cleanly, reusing it"
else
    if [ -d "$ENV_PATH" ]; then
        echo "environment at $ENV_PATH is incomplete — removing it"
        conda env remove -p "$ENV_PATH" -y || rm -rf "$ENV_PATH"
        [ -d "$ENV_PATH" ] && { echo "could not remove $ENV_PATH" >&2; exit 1; }
    fi
    echo "creating $ENV_PATH"
    conda create -p "$ENV_PATH" -y python=3.11 pip
    "$ENV_PATH/bin/pip" install --upgrade pip
    # Pin torch<2.16: PyTorch 2.16 removed torch.jit.script, breaking cuequivariance_ops_torch
    "$ENV_PATH/bin/pip" install "torch<2.16" "boltz[cuda]"
    "$ENV_PATH/bin/pip" install numpy scipy biopython
fi

PY="$ENV_PATH/bin/python"
BOLTZ="$ENV_PATH/bin/boltz"

"$PY" -c "import torch; print('torch', torch.__version__, 'cuda build', torch.version.cuda)"
[ -x "$BOLTZ" ] || { echo "boltz binary not found at $BOLTZ" >&2; exit 1; }
echo "boltz: $BOLTZ"
"$BOLTZ" predict --help | grep -q "write_full_pae" || {
    echo "WARNING: --write_full_pae not listed in boltz predict --help — inspect CLI flags!" >&2; }

echo "$ENV_PATH" > "$BUNDLE/env/ENV_PATH"
{
    echo "built: $(date -Is)"
    echo "host: $(hostname)"
    "$PY" -c "import torch, boltz, sys; print('python', sys.version.split()[0]); \
print('torch', torch.__version__); print('boltz', getattr(boltz,'__version__','?'))"
    "$ENV_PATH/bin/pip" freeze
} > "$BUNDLE/env/pins.txt" 2>&1

# --- Model weights, pulled here where there is outbound network -------------
echo
echo "fetching model weights into $BOLTZ_CACHE (~12 GB, slow the first time)"
"$PY" - <<'PY'
import os
from pathlib import Path
cache = Path(os.environ["BOLTZ_CACHE"])
try:
    from boltz.main import download_boltz2
    download_boltz2(cache)
    print("weights ready")
except Exception as exc:
    print(f"could not pre-fetch automatically ({exc}).")
    print("Fall back to running one tiny prediction HERE on the login node once,")
    print("purely so the download happens where there is internet.")
PY
du -sh "$BOLTZ_CACHE" 2>/dev/null || true

cat <<EOF

--------------------------------------------------------------------
Setup done. Next, in order:

  1) Check live Klone ckpt-all GPU feature names & build inputs:
     sinfo -p ckpt-all -o "%10N %10t %16G %f" | grep -v "(null)" | head -40
     $PY scripts/build_inputs.py --bundle .
     mkdir -p logs

  2) SMOKE-TEST ON A GPU (do NOT run boltz on the login node):
     Tests row 0 (the largest complex) at production settings to verify
     VRAM, CUDA kernels, full PAE output, and metrics parsing:

     salloc -A srlab -p ckpt-all --gpus=1 --constraint="a40|l40|l40s|a100|h200" \\
            --cpus-per-task=4 --mem=64G --time=1:00:00
     cd $BUNDLE
     export BOLTZ_CACHE=$BOLTZ_CACHE
     N=\$(( \$(wc -l < manifest/run_list.tsv) - 1 ))
     time $PY scripts/run_block.py --bundle . --task-id 0 --ntasks \$N \\
          --batch 1 --large-batch 1 --boltz $BOLTZ --cache $BOLTZ_CACHE

     # confirm .cif, confidence .json, and PAE .npz all landed and parse cleanly:
     ls -lh results/cif results/confidence results/pae
     $PY scripts/collect_metrics.py --bundle . && head -2 results/metrics.tsv

  3) Launch a 5-task canary first, then the rest of the array:
     sbatch --array=0-4 scripts/array.slurm
     # after confirming logs/cofold_*_0.out looks healthy:
     sbatch --array=5-199%40 scripts/array.slurm
     bash scripts/progress.sh
--------------------------------------------------------------------
EOF
