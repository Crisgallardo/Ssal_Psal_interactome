#!/usr/bin/env python3
"""Step 2 — one Boltz YAML per pair, plus the run list the array strides over.

Run this ON THE CLUSTER, after the bundle has landed, because it bakes
ABSOLUTE msa paths into every YAML. Relative paths are resolved against the
working directory, which is not something an array task should have to get
right.

Refuses to run when any required .a3m is missing or fails query-sequence
validation (override only with --allow-missing-msa). Always regenerates YAMLs
when content changes so moving the bundle or updating sequences never leaves
stale msa paths behind.

Usage (on klone):
    python3 scripts/build_inputs.py --bundle .
    python3 scripts/build_inputs.py --bundle . --exclude-chains <chain_id>
"""
import argparse
import csv
import os
import sys

FASTAS = ["host_chains.faa", "psal_chains.faa", "psal_chains_full.faa", "negativos.faa"]


def read_fasta(path):
    seqs, key = {}, None
    if not os.path.exists(path):
        return seqs
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                key = line[1:].split()[0]
                seqs[key] = []
            elif key:
                seqs[key].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def check_a3m_query(path, expected_seq):
    """Verify the .a3m file has no NUL bytes and its first sequence matches."""
    try:
        with open(path, "rb") as fh:
            head = fh.read(max(4096, len(expected_seq) * 2 + 256))
    except OSError as exc:
        return f"unreadable ({exc})"
    if b"\x00" in head:
        return "contains NUL bytes"
    lines = [l.strip() for l in head.decode("utf-8", errors="replace").splitlines() if l.strip()]
    if len(lines) < 2 or not lines[0].startswith(">"):
        return "malformed header"
    if lines[1].upper() != expected_seq.strip().upper():
        return (f"query mismatch (a3m={len(lines[1])} aa vs fasta={len(expected_seq)} aa)")
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", default=".")
    ap.add_argument("--max-tokens", type=int, default=0,
                    help="drop pairs larger than this from the run list (0 = keep all)")
    ap.add_argument("--exclude-chains", nargs="*", default=[],
                    help="optional chain_id(s) to omit from the run list")
    ap.add_argument("--allow-missing-msa", action="store_true",
                    help="escape hatch; the default refusal is there for a reason")
    args = ap.parse_args()

    bundle = os.path.abspath(args.bundle)
    msa_dir = os.path.join(bundle, "msa")
    yaml_dir = os.path.join(bundle, "yaml")
    excluded = set(args.exclude_chains)

    seqs = {}
    have_trimmed = os.path.exists(os.path.join(bundle, "fasta", "psal_chains.faa"))
    for name in FASTAS:
        if name == "psal_chains_full.faa" and have_trimmed:
            continue
        seqs.update(read_fasta(os.path.join(bundle, "fasta", name)))
    print(f"sequences loaded: {len(seqs)}"
          + ("  (P. salmonis signal-peptide trimmed)" if have_trimmed
             else "  (P. salmonis full length, no signal-peptide trim)"))

    alignments = set()
    if os.path.isdir(msa_dir):
        alignments = {f[:-4] for f in os.listdir(msa_dir) if f.endswith(".a3m")}
    if not alignments and not args.allow_missing_msa:
        sys.exit(f"REFUSING: {msa_dir} holds no .a3m files.\n"
                 "Run scripts/make_msas.py off-cluster first, then rsync again.\n"
                 "Folding without MSAs silently produces meaningless models.")

    manifest = os.path.join(bundle, "manifest", "pair_manifest.tsv")
    with open(manifest) as fh:
        pairs = list(csv.DictReader(fh, delimiter="\t"))

    used_chains = set()
    for row in pairs:
        ca, cb = row["chain_a"], row["chain_b"]
        if ca in excluded or cb in excluded:
            continue
        used_chains.add(ca)
        used_chains.add(cb)

    missing_msa, bad_msa = [], []
    for cid in sorted(used_chains):
        if cid.startswith("neg_shuf_") or cid not in seqs:
            continue
        if cid not in alignments:
            missing_msa.append(cid)
            continue
        err = check_a3m_query(os.path.join(msa_dir, cid + ".a3m"), seqs[cid])
        if err:
            bad_msa.append((cid, err))

    if bad_msa:
        sample = "\n  ".join(f"{c}: {e}" for c, e in bad_msa[:10])
        sys.exit(f"REFUSING: {len(bad_msa)} .a3m files failed validation:\n  {sample}\n"
                 "Re-run scripts/make_msas.py to regenerate them.")

    if missing_msa and not args.allow_missing_msa:
        sample = ", ".join(missing_msa[:12]) + (" ..." if len(missing_msa) > 12 else "")
        sys.exit(f"REFUSING: {len(missing_msa)} chains are missing .a3m files:\n  {sample}\n"
                 "Run scripts/make_msas.py until all required alignments exist, "
                 "or pass --allow-missing-msa to override.")

    run_rows, skipped_size, skipped_excl, missing_seq = [], [], [], []
    written = 0
    for row in pairs:
        pid, ca, cb = row["pair_id"], row["chain_a"], row["chain_b"]
        if ca in excluded or cb in excluded:
            skipped_excl.append(pid)
            continue
        if ca not in seqs or cb not in seqs:
            missing_seq.append(pid)
            continue
        tokens = len(seqs[ca]) + len(seqs[cb])
        if args.max_tokens and tokens > args.max_tokens:
            skipped_size.append(pid)
            continue

        sub = os.path.join(yaml_dir, row["conjunto"])
        os.makedirs(sub, exist_ok=True)
        out = os.path.join(sub, pid + ".yaml")

        lines = ["version: 1", "sequences:"]
        for letter, cid in (("A", ca), ("B", cb)):
            if cid.startswith("neg_shuf_") or cid not in alignments:
                msa = "empty"
            else:
                msa = os.path.join(msa_dir, cid + ".a3m")
            lines += ["  - protein:",
                      f"      id: {letter}",
                      f"      sequence: {seqs[cid]}",
                      f"      msa: {msa}"]
        content = "\n".join(lines) + "\n"
        need_write = True
        if os.path.exists(out):
            try:
                with open(out) as fh:
                    need_write = (fh.read() != content)
            except OSError:
                need_write = True
        if need_write:
            tmp = out + ".part"
            with open(tmp, "w") as fh:
                fh.write(content)
            os.replace(tmp, out)
            written += 1

        run_rows.append((pid, row["conjunto"], tokens, os.path.relpath(out, bundle)))

    # Longest pairs first: on a preemptible queue you want the expensive runs
    # started early, while short ones backfill whatever time is left.
    run_rows.sort(key=lambda r: -r[2])

    run_list = os.path.join(bundle, "manifest", "run_list.tsv")
    tmp_rl = run_list + ".part"
    with open(tmp_rl, "w") as fh:
        fh.write("run_id\tset\ttokens\tyaml\n")
        for r in run_rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    os.replace(tmp_rl, run_list)

    print(f"YAMLs under {yaml_dir}  ({written} written/updated)")
    print(f"run list: {run_list}  ({len(run_rows)} runs)")
    if skipped_excl:
        print(f"dropped by --exclude-chains: {len(skipped_excl)}")
    if skipped_size:
        print(f"dropped for size (> {args.max_tokens} tokens): {len(skipped_size)}")
    if missing_seq:
        print(f"dropped, sequence not found: {len(missing_seq)}")
    if missing_msa:
        print(f"\nWARNING — {len(missing_msa)} chains have no .a3m and will fold "
              f"single-sequence:\n  " + ", ".join(missing_msa[:12])
              + (" ..." if len(missing_msa) > 12 else ""))


if __name__ == "__main__":
    main()
