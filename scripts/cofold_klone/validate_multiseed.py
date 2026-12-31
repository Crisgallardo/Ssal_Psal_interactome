#!/usr/bin/env python3
"""Multi-seed Boltz-2 validation for top calibrated screening hits.

Runs each candidate pair in `manifest/validate_multiseed_pairs.tsv` across
multiple independent seeds (default: 101,202,303) with `--diffusion_samples 3`
(9 models/pair) and `--write_full_pae`.

Preemption-safe on UW Klone `ckpt-all`:
  - Strided ownership across SLURM array tasks (`pair_idx % ntasks == task_id`)
  - Atomic harvest per (pair, seed) with `model_<m>.cif` copied LAST
  - Skips any (pair, seed) whose `model_0..k.cif` already exist
  - Handles SIGTERM cleanly without marking interrupted runs as failed

Also includes `--collect` to aggregate per-pair mean/median/std scores and
cross-seed interface residue Jaccard reproducibility into
`results/validation_summary.tsv` and `results/validation_models.tsv`.

Usage:
    # Run one array task on Klone:
    python3 scripts/validate_multiseed.py --bundle . --task-id 0 --ntasks 13 \
        --boltz "$(cat env/ENV_PATH)/bin/boltz"

    # Aggregate results (safe mid-run or at end):
    python3 scripts/validate_multiseed.py --bundle . --collect
"""
import argparse
import csv
import json
import math
import os
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
import time

try:
    import numpy as np
except ImportError:
    np = None

_PREEMPTED = False
_ACTIVE_PROC = None


def _handle_signal(signum, _frame):
    global _PREEMPTED
    _PREEMPTED = True
    print(f"received signal {signum} — stopping cleanly for requeue", flush=True)
    if _ACTIVE_PROC is not None and _ACTIVE_PROC.poll() is None:
        try:
            _ACTIVE_PROC.terminate()
        except OSError:
            pass


def load_yaml_map(bundle):
    rl = os.path.join(bundle, "manifest", "run_list.tsv")
    with open(rl) as fh:
        return {r["run_id"]: r["yaml"] for r in csv.DictReader(fh, delimiter="\t")}


def load_targets(bundle, list_path):
    with open(list_path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def seed_dir(bundle, uid, seed):
    return os.path.join(bundle, "results", "validation", uid, f"seed_{seed}")


def is_seed_done(bundle, uid, seed, samples):
    sdir = seed_dir(bundle, uid, seed)
    for m in range(samples):
        f = os.path.join(sdir, f"{uid}_model_{m}.cif")
        if not (os.path.exists(f) and os.path.getsize(f) > 0):
            return False
    return True


def harvest_seed(bundle, stage_out, stage_name, uid, seed, samples):
    pdir = os.path.join(stage_out, "boltz_results_" + stage_name, "predictions", uid)
    sdir = seed_dir(bundle, uid, seed)
    os.makedirs(sdir, exist_ok=True)
    landed = 0
    for m in range(samples):
        src_cif = os.path.join(pdir, f"{uid}_model_{m}.cif")
        src_conf = os.path.join(pdir, f"confidence_{uid}_model_{m}.json")
        if not (os.path.exists(src_cif) and os.path.getsize(src_cif) > 0):
            continue
        if not (os.path.exists(src_conf) and os.path.getsize(src_conf) > 0):
            continue
        files = [
            f"plddt_{uid}_model_{m}.npz",
            f"pae_{uid}_model_{m}.npz",
            f"confidence_{uid}_model_{m}.json",
            f"{uid}_model_{m}.cif",  # copied LAST as atomic completion marker
        ]
        for fname in files:
            src = os.path.join(pdir, fname)
            if not os.path.exists(src):
                continue
            dst = os.path.join(sdir, fname)
            tmp = dst + ".part"
            shutil.copyfile(src, tmp)
            os.replace(tmp, dst)
        landed += 1
    return landed == samples


def run_one_seed(bundle, boltz_cmd, cache, yaml_rel, seed, samples, steps, log_path):
    global _ACTIVE_PROC
    tmp_root = os.environ.get("TMPDIR", "/tmp")
    os.makedirs(tmp_root, exist_ok=True)
    stage = tempfile.mkdtemp(prefix="valin_", dir=tmp_root)
    stage_name = os.path.basename(stage)
    os.symlink(os.path.join(bundle, yaml_rel), os.path.join(stage, os.path.basename(yaml_rel)))
    stage_out = tempfile.mkdtemp(prefix="valout_", dir=tmp_root)

    cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", "4") or "4")
    workers = str(max(1, min(cpus, 4)))

    cmd = shlex.split(boltz_cmd) + [
        "predict", stage,
        "--out_dir", stage_out,
        "--cache", cache,
        "--model", os.environ.get("BOLTZ_MODEL", "boltz2"),
        "--diffusion_samples", str(samples),
        "--sampling_steps", str(steps),
        "--seed", str(seed),
        "--output_format", "mmcif",
        "--write_full_pae",
        "--num_workers", workers,
        "--accelerator", "gpu",
    ]
    with open(log_path, "ab") as log:
        log.write(f"\n=== {time.strftime('%F %T')}  {' '.join(cmd)}\n".encode())
        log.flush()
        proc = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT)
        _ACTIVE_PROC = proc
        try:
            rc = proc.wait()
        finally:
            _ACTIVE_PROC = None
    return rc, stage_out, stage_name, stage


def collect_validation(bundle, list_path, seeds, samples):
    if np is None:
        sys.exit("needs numpy to collect validation metrics")
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import collect_metrics as cm

    targets = load_targets(bundle, list_path)
    out_models = os.path.join(bundle, "results", "validation_models.tsv")
    out_summary = os.path.join(bundle, "results", "validation_summary.tsv")

    model_rows = []
    summary_rows = []

    for t in targets:
        uid = t["run_id"]
        per_model = []
        if_sets = []
        for s in seeds:
            sdir = seed_dir(bundle, uid, s)
            for m in range(samples):
                cif = os.path.join(sdir, f"{uid}_model_{m}.cif")
                conf_p = os.path.join(sdir, f"confidence_{uid}_model_{m}.json")
                pae_p = os.path.join(sdir, f"pae_{uid}_model_{m}.npz")
                if not (os.path.exists(cif) and os.path.exists(conf_p)):
                    continue
                try:
                    with open(conf_p) as fh:
                        conf = json.load(fh)
                    iface = cm.interface(cm.parse_cif(cif))
                    if iface is None:
                        continue
                    pae = None
                    if os.path.exists(pae_p):
                        z = np.load(pae_p)
                        pae = z[z.files[0]].astype(np.float32)
                        if pae.ndim == 3:
                            pae = pae[0]
                    pae_if = None
                    if pae is not None and iface["res_a"] and iface["res_b"]:
                        la = iface["len_a"]
                        ia = [r - 1 for r in iface["res_a"] if 0 < r <= la and (r - 1) < pae.shape[0]]
                        ib = [la + r - 1 for r in iface["res_b"] if 0 < r <= iface["len_b"] and (la + r - 1) < pae.shape[0]]
                        if ia and ib:
                            pae_if = np.concatenate([pae[np.ix_(ia, ib)].ravel(), pae[np.ix_(ib, ia)].ravel()])

                    ipx = cm.cross_iptm(conf)
                    pd2 = cm.pdockq2(iface["if_plddt"], pae_if)
                    ips = cm.ipsae(pae, iface["len_a"], iface["len_b"])
                    mpae = float(np.min(pae_if)) if pae_if is not None and len(pae_if) else float("nan")
                    rec = {
                        "run_id": uid,
                        "seed": s,
                        "model": m,
                        "iptm_cross": round(ipx, 4) if ipx is not None else "",
                        "pdockq2": round(pd2, 4),
                        "ipsae": round(ips, 4),
                        "min_pae_if": round(mpae, 3) if not math.isnan(mpae) else "",
                        "if_plddt": round(iface["if_plddt"], 2) if iface["if_plddt"] == iface["if_plddt"] else "",
                        "n_if_res": iface["n_if_res"],
                    }
                    model_rows.append(rec)
                    per_model.append((ipx or 0.0, pd2, ips, mpae))
                    if_sets.append(set(("A", r) for r in iface["res_a"]) | set(("B", r) for r in iface["res_b"]))
                except Exception as exc:
                    print(f"  skip {uid} seed={s} m={m}: {exc}")

        if not per_model:
            continue

        # Pairwise Jaccard overlap of interface residues across models
        jacc = []
        for i in range(len(if_sets)):
            for j in range(i + 1, len(if_sets)):
                u = len(if_sets[i] | if_sets[j])
                jacc.append(len(if_sets[i] & if_sets[j]) / u if u else 0.0)

        ipxs = [x[0] for x in per_model]
        pd2s = [x[1] for x in per_model]
        ipss = [x[2] for x in per_model]
        mpaes = [x[3] for x in per_model if not math.isnan(x[3])]

        summary_rows.append({
            "run_id": uid,
            "tier": t.get("tier", ""),
            "flags": t.get("flags", ""),
            "n_models": len(per_model),
            "iptm_med": round(float(np.median(ipxs)), 4),
            "iptm_mean": round(float(np.mean(ipxs)), 4),
            "iptm_std": round(float(np.std(ipxs)), 4),
            "pdockq2_med": round(float(np.median(pd2s)), 4),
            "pdockq2_mean": round(float(np.mean(pd2s)), 4),
            "pdockq2_std": round(float(np.std(pd2s)), 4),
            "ipsae_med": round(float(np.median(ipss)), 4),
            "ipsae_mean": round(float(np.mean(ipss)), 4),
            "ipsae_std": round(float(np.std(ipss)), 4),
            "min_pae_med": round(float(np.median(mpaes)), 3) if mpaes else "",
            "iface_jaccard_med": round(float(np.median(jacc)), 3) if jacc else "",
        })

    if model_rows:
        with open(out_models, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(model_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(model_rows)
    if summary_rows:
        summary_rows.sort(key=lambda r: (r["pdockq2_med"], r["ipsae_med"], r["iptm_med"]), reverse=True)
        with open(out_summary, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(summary_rows)
    print(f"collected {len(model_rows)} models across {len(summary_rows)}/{len(targets)} pairs -> {out_summary}")


def main():
    signal.signal(signal.SIGTERM, _handle_signal)
    if hasattr(signal, "SIGUSR1"):
        signal.signal(signal.SIGUSR1, _handle_signal)

    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", default=".")
    ap.add_argument("--list", default=None,
                    help="TSV with run_id column (default: manifest/validate_multiseed_pairs.tsv)")
    ap.add_argument("--seeds", default="101,202,303")
    ap.add_argument("--samples", type=int, default=3)
    ap.add_argument("--steps", type=int, default=200)
    ap.add_argument("--task-id", type=int, default=0)
    ap.add_argument("--ntasks", type=int, default=1)
    ap.add_argument("--boltz", default="boltz")
    ap.add_argument("--cache", default=None)
    ap.add_argument("--collect", action="store_true")
    args = ap.parse_args()

    bundle = os.path.abspath(args.bundle)
    list_path = args.list or os.path.join(bundle, "manifest", "validate_multiseed_pairs.tsv")
    seeds = [int(x) for x in args.seeds.split(",") if x.strip()]

    if args.collect:
        collect_validation(bundle, list_path, seeds, args.samples)
        return

    cache = args.cache or os.path.join(bundle, "env", "boltz_cache")
    os.makedirs(os.path.join(bundle, "results", "validation", "logs"), exist_ok=True)
    log_path = os.path.join(bundle, "results", "validation", "logs", f"val_{args.task_id:03d}.log")

    ymap = load_yaml_map(bundle)
    targets = load_targets(bundle, list_path)
    mine = [t for i, t in enumerate(targets) if i % args.ntasks == args.task_id]

    print(f"validation task {args.task_id}/{args.ntasks}: owns {len(mine)} pairs x {len(seeds)} seeds x {args.samples} samples",
          flush=True)

    done_seeds = 0
    for t in mine:
        uid = t["run_id"]
        yrel = ymap.get(uid)
        if not yrel:
            print(f"  SKIP {uid}: not found in manifest/run_list.tsv", flush=True)
            continue
        for s in seeds:
            if _PREEMPTED:
                sys.exit(143)
            if is_seed_done(bundle, uid, s, args.samples):
                continue
            t0 = time.time()
            rc, so, sn, si = run_one_seed(
                bundle, args.boltz, cache, yrel, s, args.samples, args.steps, log_path)
            ok = harvest_seed(bundle, so, sn, uid, s, args.samples)
            shutil.rmtree(si, ignore_errors=True)
            shutil.rmtree(so, ignore_errors=True)
            print(f"  {uid} seed={s}: ok={ok} rc={rc} {time.time() - t0:.0f}s", flush=True)
            if _PREEMPTED and not ok:
                sys.exit(143)
            if ok:
                done_seeds += 1

    print(f"validation task {args.task_id} finished: {done_seeds} (pair,seed) runs landed", flush=True)


if __name__ == "__main__":
    main()
