#!/usr/bin/env python3
"""The array task body. Four properties make this safe on a checkpoint queue:

1. STRIDED OWNERSHIP — task i owns run-list rows where index % ntasks == i.
   No coordination, no shared state, no lock file. Tasks cannot collide.
2. SKIP-IF-DONE — every pass re-reads the run list and drops runs whose final
   .cif already exists and is non-empty. A requeued task loses at most the
   in-flight pair(s).
3. WRITE-THEN-RENAME — results are harvested to <uid>.ext.part and os.replace'd
   onto the final name (atomic on POSIX). The .cif is copied LAST, so its
   presence means confidence, pLDDT, and full PAE all landed first.
4. PREEMPTION & OOM RESILIENCE — large complexes (> --large-tokens, default
   1200) run in small batches (--large-batch, default 2) to bound OOM blast
   radius and preemption loss; normal pairs run in batches of --batch (default
   6) to amortize Boltz-2's ~1-2 min model load. On SIGTERM (ckpt preemption or
   walltime), completed predictions in the in-flight batch are harvested before
   cleaning up $TMPDIR and exiting.

Usage (normally from array.slurm):
    python3 scripts/run_block.py --bundle . --task-id 0 --ntasks 200 --batch 6

To time a single pair at production settings, give it a stride of one:
    python3 scripts/run_block.py --bundle . --task-id 0 --ntasks <n_runs> --batch 1
"""
import argparse
import csv
import os
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
import time

OOM_MARKERS = ("out of memory", "CUDA out of memory", "OutOfMemoryError",
               "CUBLAS_STATUS_ALLOC_FAILED")

_PREEMPTED = False
_ACTIVE_PROC = None


def _handle_signal(signum, _frame):
    global _PREEMPTED
    _PREEMPTED = True
    print(f"received signal {signum} — salvaging completed outputs before exit",
          flush=True)
    if _ACTIVE_PROC is not None and _ACTIVE_PROC.poll() is None:
        try:
            _ACTIVE_PROC.terminate()
        except OSError:
            pass


def load_runs(bundle):
    path = os.path.join(bundle, "manifest", "run_list.tsv")
    if not os.path.exists(path):
        sys.exit(f"no run list at {path} — run scripts/build_inputs.py first")
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def is_done(bundle, uid):
    f = os.path.join(bundle, "results", "cif", uid + ".cif")
    return os.path.exists(f) and os.path.getsize(f) > 0


def is_poisoned(bundle, uid):
    return os.path.exists(os.path.join(bundle, "results", "failed", uid + ".txt"))


def harvest(bundle, stage_out, stage_name, uid):
    """Copy one run's outputs into results/, structure file LAST."""
    pdir = os.path.join(stage_out, "boltz_results_" + stage_name, "predictions", uid)
    src_cif = os.path.join(pdir, uid + "_model_0.cif")
    src_conf = os.path.join(pdir, f"confidence_{uid}_model_0.json")
    src_pae = os.path.join(pdir, f"pae_{uid}_model_0.npz")
    src_plddt = os.path.join(pdir, f"plddt_{uid}_model_0.npz")

    if not (os.path.exists(src_cif) and os.path.getsize(src_cif) > 0):
        return False
    if not (os.path.exists(src_conf) and os.path.getsize(src_conf) > 0):
        return False
    if not os.path.exists(src_pae):
        print(f"  WARNING: {uid} missing pae_{uid}_model_0.npz "
              f"(is --write_full_pae enabled?)", flush=True)

    items = [
        ("cif", src_cif, ".cif"),
        ("confidence", src_conf, ".json"),
        ("pae", src_pae, ".npz"),
        ("plddt", src_plddt, ".npz"),
    ]
    for sub, src, ext in items[::-1]:          # structure last
        if not os.path.exists(src):
            continue
        dst_dir = os.path.join(bundle, "results", sub)
        os.makedirs(dst_dir, exist_ok=True)
        tmp = os.path.join(dst_dir, uid + ext + ".part")
        shutil.copyfile(src, tmp)
        os.replace(tmp, os.path.join(dst_dir, uid + ext))
    return True


def make_batches(todo, batch_size, large_batch_size, large_tokens):
    """Partition todo into batches: small batches for large complexes, normal
    batches for medium/small complexes."""
    batches, cur, cur_limit = [], [], batch_size
    for r in todo:
        tok = int(r.get("tokens", 0) or 0)
        lim = large_batch_size if (large_tokens > 0 and tok > large_tokens) else batch_size
        if cur and (len(cur) >= cur_limit or lim != cur_limit):
            batches.append(cur)
            cur = []
        cur_limit = lim
        cur.append(r)
        if len(cur) >= cur_limit:
            batches.append(cur)
            cur = []
    if cur:
        batches.append(cur)
    return batches


def _num_workers():
    if os.environ.get("BOLTZ_NUM_WORKERS"):
        return os.environ["BOLTZ_NUM_WORKERS"]
    cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", "4") or "4")
    return str(max(1, min(cpus, 4)))


def run_boltz(bundle, boltz_cmd, cache, yamls, seed, extra, log_path):
    """Fold a group of YAMLs in one Boltz invocation. Returns (rc, stage_out, name, stage_in)."""
    global _ACTIVE_PROC
    tmp_root = os.environ.get("TMPDIR", "/tmp")
    os.makedirs(tmp_root, exist_ok=True)
    stage = tempfile.mkdtemp(prefix="boltzin_", dir=tmp_root)
    stage_name = os.path.basename(stage)
    for y in yamls:
        os.symlink(os.path.join(bundle, y), os.path.join(stage, os.path.basename(y)))
    stage_out = tempfile.mkdtemp(prefix="boltzout_", dir=tmp_root)

    cmd = shlex.split(boltz_cmd) + [
        "predict", stage,
        "--out_dir", stage_out,
        "--cache", cache,
        "--model", os.environ.get("BOLTZ_MODEL", "boltz2"),
        "--diffusion_samples", os.environ.get("SAMPLES", "1"),
        "--sampling_steps", os.environ.get("STEPS", "200"),
        "--seed", str(seed),
        "--output_format", "mmcif",
        "--write_full_pae",
        "--num_workers", _num_workers(),
        "--accelerator", "gpu",
    ] + extra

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


def tail(path, n=4000):
    try:
        with open(path, "rb") as fh:
            fh.seek(0, os.SEEK_END)
            fh.seek(max(0, fh.tell() - n))
            return fh.read().decode(errors="replace")
    except OSError:
        return ""


def main():
    signal.signal(signal.SIGTERM, _handle_signal)
    if hasattr(signal, "SIGUSR1"):
        signal.signal(signal.SIGUSR1, _handle_signal)

    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", required=True)
    ap.add_argument("--task-id", type=int, required=True)
    ap.add_argument("--ntasks", type=int, required=True)
    ap.add_argument("--batch", type=int, default=6,
                    help="batch size for complexes <= --large-tokens")
    ap.add_argument("--large-batch", type=int, default=2,
                    help="batch size for complexes > --large-tokens")
    ap.add_argument("--large-tokens", type=int, default=1200,
                    help="token threshold for switching to --large-batch")
    ap.add_argument("--boltz", default="boltz")
    ap.add_argument("--cache", default=None)
    args = ap.parse_args()

    bundle = os.path.abspath(args.bundle)
    cache = args.cache or os.path.join(bundle, "env", "boltz_cache")
    for sub in ("cif", "confidence", "pae", "plddt", "flags", "failed", "logs"):
        os.makedirs(os.path.join(bundle, "results", sub), exist_ok=True)
    log_path = os.path.join(bundle, "results", "logs", f"task_{args.task_id:04d}.log")

    runs = load_runs(bundle)
    mine = [r for i, r in enumerate(runs) if i % args.ntasks == args.task_id]
    todo = [r for r in mine
            if not is_done(bundle, r["run_id"]) and not is_poisoned(bundle, r["run_id"])]

    print(f"task {args.task_id}/{args.ntasks}: owns {len(mine)} runs, "
          f"{len(todo)} still to do", flush=True)
    if not todo:
        print("nothing left for this task", flush=True)
        return

    batches = make_batches(todo, args.batch, args.large_batch, args.large_tokens)
    done_here = 0
    for bidx, group in enumerate(batches):
        if _PREEMPTED:
            break
        group = [r for r in group if not is_done(bundle, r["run_id"])]
        if not group:
            continue

        seed = (args.task_id * 1000 + bidx) % 100000
        t0 = time.time()
        rc, stage_out, stage_name, stage_in = run_boltz(
            bundle, args.boltz, cache, [r["yaml"] for r in group], seed, [], log_path)

        landed = [r["run_id"] for r in group
                  if harvest(bundle, stage_out, stage_name, r["run_id"])]
        shutil.rmtree(stage_in, ignore_errors=True)
        shutil.rmtree(stage_out, ignore_errors=True)
        done_here += len(landed)
        max_tok = max(int(r.get("tokens", 0) or 0) for r in group)
        print(f"  batch {bidx + 1}/{len(batches)} (n={len(group)}, max_tok={max_tok}): "
              f"{len(landed)} landed, rc={rc}, {time.time() - t0:.0f}s", flush=True)

        if _PREEMPTED:
            print(f"task {args.task_id} preempted cleanly after {done_here} runs",
                  flush=True)
            sys.exit(143)

        stragglers = [r for r in group if not is_done(bundle, r["run_id"])]
        if not stragglers:
            continue

        # Retry what did not land. If OOM occurred, drop MSA depth and FLAG
        # those runs so they are excluded from null calibration.
        oom = any(m.lower() in tail(log_path).lower() for m in OOM_MARKERS)
        extra = (["--subsample_msa", "--num_subsampled_msa", "512",
                  "--max_msa_seqs", "2048"] if oom else [])
        for r in stragglers:
            if _PREEMPTED:
                sys.exit(143)
            uid = r["run_id"]
            rc2, so2, sn2, si2 = run_boltz(
                bundle, args.boltz, cache, [r["yaml"]], seed, extra, log_path)
            ok = harvest(bundle, so2, sn2, uid)
            shutil.rmtree(si2, ignore_errors=True)
            shutil.rmtree(so2, ignore_errors=True)
            if _PREEMPTED and not ok:
                sys.exit(143)
            if ok:
                done_here += 1
                if extra:
                    with open(os.path.join(bundle, "results", "flags", uid + ".txt"), "w") as fh:
                        fh.write("reduced_msa_depth after OOM: "
                                 "--subsample_msa --num_subsampled_msa 512 "
                                 "--max_msa_seqs 2048\n"
                                 "EXCLUDE from control calibration.\n")
                print(f"    retry ok: {uid}" + ("  [reduced MSA depth]" if extra else ""),
                      flush=True)
            else:
                with open(os.path.join(bundle, "results", "failed", uid + ".txt"), "w") as fh:
                    fh.write(f"batch rc={rc}\nsolo rc={rc2}\noom_detected={oom}\n"
                             f"tokens={r['tokens']}\nyaml={r['yaml']}\n")
                print(f"    FAILED: {uid} (rc={rc2})", flush=True)

    print(f"task {args.task_id} finished: {done_here} runs completed this pass",
          flush=True)


if __name__ == "__main__":
    main()
