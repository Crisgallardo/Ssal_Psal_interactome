# `scripts/cofold_klone/` — Boltz-2 Co-Folding on UW Hyak Klone (`ckpt-all`)

Method-only scripts to run large-scale protein–protein co-folding screens with **Boltz-2** on UW Hyak Klone's preemptible **`ckpt-all`** GPU partition.

> Input FASTAs, expression-filtered pair manifests, precomputed MSAs, and folding outputs live outside git (in a local/cluster bundle directory under `/gscratch/`).

## Expected Bundle Layout

```text
<bundle>/
├── fasta/
│   ├── host_chains.faa
│   ├── psal_chains.faa        # optional signal-peptide-trimmed; falls back to psal_chains_full.faa
│   ├── psal_chains_full.faa
│   └── negativos.faa
├── manifest/
│   └── pair_manifest.tsv      # columns: pair_id, chain_a, chain_b, conjunto, tokens
├── msa/                       # populated off-cluster by make_msas.py (<chain_id>.a3m)
├── scripts/                   # copy of scripts/cofold_klone/*
├── env/                       # created by 00_setup.sh (boltz_cache, ENV_PATH, pins.txt)
├── yaml/                      # generated on Klone by build_inputs.py (absolute MSA paths)
├── logs/                      # SLURM stdout/stderr
└── results/                   # cif/, confidence/, pae/, plddt/, flags/, failed/, logs/, metrics.tsv
```

## Quick Runbook (Exact Order)

### 1. Precompute per-chain MSAs off-cluster (local machine, resumable)
Klone compute nodes have no outbound internet, so generate one `.a3m` per unique non-shuffled chain locally (shuffled `neg_shuf_*` decoys deliberately use `msa: empty`):
```bash
python3 scripts/make_msas.py --bundle <bundle> --polite 3 --max-seqs 8192
python3 scripts/make_msas.py --bundle <bundle> --verify
```

### 2. Inspect Klone `ckpt-all` capacity & sync bundle to `/gscratch`
```bash
ssh <user>@klone.hyak.uw.edu \
  'hyakalloc; df -h /gscratch/<lab>; sinfo -p ckpt-all -o "%10N %10t %16G %f" | grep -v "(null)" | head -40'

rsync -avP <bundle>/ <user>@klone.hyak.uw.edu:/gscratch/<lab>/<user>/cofold_klone/
```

### 3. Install Boltz-2 environment & pre-fetch weights (Klone login node, once)
```bash
ssh <user>@klone.hyak.uw.edu
cd /gscratch/<lab>/<user>/cofold_klone
bash scripts/00_setup.sh
"$(cat env/ENV_PATH)/bin/python" scripts/build_inputs.py --bundle .
```

### 4. Interactive GPU smoke test (largest complex first)
```bash
salloc -A srlab -p ckpt-all --gpus=1 --constraint="a40|l40|l40s|a100|h200" \
       --cpus-per-task=4 --mem=64G --time=1:00:00
cd /gscratch/<lab>/<user>/cofold_klone
PY="$(cat env/ENV_PATH)/bin/python"
BOLTZ="$(cat env/ENV_PATH)/bin/boltz"
N=$(( $(wc -l < manifest/run_list.tsv) - 1 ))
time "$PY" scripts/run_block.py --bundle . --task-id 0 --ntasks "$N" \
     --batch 1 --large-batch 1 --boltz "$BOLTZ" --cache env/boltz_cache

# Confirm .cif, confidence .json, and PAE .npz all landed and parse cleanly:
ls -lh results/cif results/confidence results/pae
"$PY" scripts/collect_metrics.py --bundle . && head -2 results/metrics.tsv
```

### 5. Staged launch on `ckpt-all`
```bash
# 5-task canary first:
sbatch --array=0-4 scripts/array.slurm
# After inspecting logs/cofold_*_0.out and results/logs/task_0000.log:
sbatch --array=5-199%40 scripts/array.slurm
```

### 6. Monitor & collect metrics (safe while array is running)
```bash
bash scripts/progress.sh
"$(cat env/ENV_PATH)/bin/python" scripts/collect_metrics.py --bundle .
```

### 7. Multi-seed validation of top calibrated hits (`3 seeds × 3 diffusion samples`)
List candidate `run_id`s in `manifest/validate_multiseed_pairs.tsv`, submit the validation array, and aggregate per-pair medians/SDs plus cross-seed interface residue Jaccard overlap:
```bash
sbatch scripts/validate_multiseed.slurm
"$(cat env/ENV_PATH)/bin/python" scripts/validate_multiseed.py --bundle . --collect
```

## Klone Design Notes
- **Preemption safety:** `ckpt-all` GPU jobs auto-requeue every ~8–9 h or on owner preemption. `array.slurm` sets `--requeue`, `--open-mode=append`, and `--signal=B:TERM@60`. `run_block.py` uses strided ownership (`index % ntasks == task_id`), skips finished `.cif` outputs, salvages completed predictions and cleans `$TMPDIR` on `SIGTERM`, and writes atomically (`.part` → `os.replace`, `.cif` last).
- **GPU constraints:** `a40|l40|l40s|a100|h200` (40–141 GB VRAM, SM ≥ 8.0) accommodates ~2,000-token complexes and runs Boltz-2 `cuequivariance` CUDA kernels natively (excluding Turing `2080ti`/`titan`/`rtx6k`).
- **Full PAE output:** `run_block.py` explicitly passes `--write_full_pae` so `collect_metrics.py` can compute PAE-based interface metrics (`pdockq2`, `ipsae`, `min_pae_if`, `mean_pae_if`) alongside `iptm_cross`, calibrated against the negative-control null distribution.
- **Storage:** Keep conda envs, pip caches, Boltz-2 weights (~12 GB), MSAs, and outputs under `/gscratch/<lab>/` (avoid `/mmfs1/home` 10 GB quota and `/gscratch/scrubbed` 21-day purge).
