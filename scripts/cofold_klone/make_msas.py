#!/usr/bin/env python3
"""Step 0 — one MSA per unique chain, built OFF-cluster.

Queries the public ColabFold MMseqs2 server, one chain at a time, politely.
Shuffled negative decoys (`neg_shuf_*`) are skipped on purpose and folded with
`msa: empty` so the composition-matched null is not softened.

Resumable: any chain with a valid existing .a3m is skipped. Each alignment is
sanitized (NUL bytes removed, `#` MMseqs2 header comments dropped, multi-line
records joined, exact query sequence enforced as entry #1) and trimmed to the
first MAX_SEQS unique sequences, matching Boltz's default `--max_msa_seqs 8192`.
UniRef30 hits are prioritized ahead of environmental DB hits when truncating.

Usage:
    python3 scripts/make_msas.py --bundle <bundle> [--polite 3] [--max-seqs 8192]
    python3 scripts/make_msas.py --bundle <bundle> --verify
"""
import argparse
import io
import os
import sys
import tarfile
import time

try:
    import requests
except ImportError:
    requests = None

HOST = os.environ.get("MSA_SERVER", "https://api.colabfold.com")
MODE = os.environ.get("MSA_MODE", "env")  # env = UniRef30 + ColabFoldDB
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


def load_chains(bundle):
    """Collect every unique chain. psal_chains.faa (signal-peptide trimmed) wins
    over psal_chains_full.faa when both are present."""
    seqs = {}
    fdir = os.path.join(bundle, "fasta")
    have_trimmed = os.path.exists(os.path.join(fdir, "psal_chains.faa"))
    for name in FASTAS:
        if name == "psal_chains_full.faa" and have_trimmed:
            continue
        seqs.update(read_fasta(os.path.join(fdir, name)))
    return seqs


def _iter_a3m_records(text):
    """Yield (header, sequence) from raw MMseqs2/ColabFold A3M text.

    Strips NUL bytes, skips `#` metadata header lines, and joins multi-line
    sequence bodies cleanly.
    """
    cleaned = text.replace("\x00", "")
    header, chunks = None, []
    for raw in cleaned.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith(">"):
            if header is not None and chunks:
                yield header, "".join(chunks)
            header = line
            chunks = []
        elif header is not None:
            chunks.append(line)
    if header is not None and chunks:
        yield header, "".join(chunks)


def _aligned_columns(a3m_seq):
    """Count aligned columns in an A3M string (uppercase letters and gaps)."""
    return sum(1 for ch in a3m_seq if ch == "-" or ("A" <= ch <= "Z"))


def trim_a3m(parts, query_name, query_seq, max_seqs):
    """Sanitize and merge A3M texts, forcing exact query as entry #1 and
    keeping up to max_seqs unique gapless sequences."""
    qseq = query_seq.strip().upper()
    qlen = len(qseq)
    out = [f">{query_name}", qseq]
    seen = {qseq}
    nseq = 1

    if isinstance(parts, str):
        parts = [parts]

    for text in parts:
        for header, body in _iter_a3m_records(text):
            if nseq >= max_seqs:
                break
            if _aligned_columns(body) != qlen:
                continue
            gapless = body.replace("-", "").upper()
            if not gapless or gapless in seen:
                continue
            seen.add(gapless)
            out.append(header)
            out.append(body)
            nseq += 1
        if nseq >= max_seqs:
            break

    return "\n".join(out) + "\n", nseq


def _member_priority(name):
    """Prioritize UniRef30 alignments ahead of environmental DBs."""
    low = os.path.basename(name).lower()
    if "uniref" in low:
        return (0, low)
    if "bfd" in low or "env" in low or "mgnify" in low:
        return (1, low)
    return (2, low)


def validate_a3m_file(path, expected_seq):
    """Return None if valid, else an error description."""
    try:
        with open(path, "rb") as fh:
            raw = fh.read()
    except OSError as exc:
        return f"unreadable: {exc}"
    if b"\x00" in raw:
        return "contains NUL byte(s)"
    text = raw.decode("utf-8", errors="replace")
    lines = [l.strip() for l in text.splitlines() if l.strip()]
    if len(lines) < 2:
        return "fewer than 2 lines"
    if any(l.startswith("#") for l in lines):
        return "contains raw '#' comment line"
    if not lines[0].startswith(">"):
        return "does not start with '>'"
    if lines[1].upper() != expected_seq.strip().upper():
        return (f"first sequence mismatch (got {len(lines[1])} aa, "
                f"expected {len(expected_seq)} aa)")
    return None


def fetch_one(name, seq, out_path, max_seqs):
    query = f">{name}\n{seq}\n"
    r = requests.post(f"{HOST}/ticket/msa", data={"q": query, "mode": MODE}, timeout=120)
    r.raise_for_status()
    ticket = r.json()
    if ticket.get("status") == "ERROR":
        raise RuntimeError(f"server refused the query: {ticket}")
    tid = ticket["id"]
    status = {}
    for _ in range(720):  # up to an hour
        status = requests.get(f"{HOST}/ticket/{tid}", timeout=120).json()
        if status.get("status") in ("COMPLETE", "ERROR"):
            break
        time.sleep(5)
    if status.get("status") != "COMPLETE":
        raise RuntimeError(f"ticket did not complete: {status}")
    blob = requests.get(f"{HOST}/result/download/{tid}", timeout=600).content
    parts = []
    with tarfile.open(fileobj=io.BytesIO(blob)) as tar:
        members = [m for m in tar.getmembers() if m.isfile() and m.name.endswith(".a3m")]
        members.sort(key=lambda m: _member_priority(m.name))
        for member in members:
            fh = tar.extractfile(member)
            if fh is not None:
                parts.append(fh.read().decode("utf-8", errors="replace"))
    if not parts:
        raise RuntimeError("result tarball contained no .a3m")
    text, nseq = trim_a3m(parts, name, seq, max_seqs)
    if nseq == 0:
        raise RuntimeError("trimmed alignment is empty")
    tmp = out_path + ".part"
    with open(tmp, "w", encoding="utf-8") as fh:
        fh.write(text)
    err = validate_a3m_file(tmp, seq)
    if err:
        os.remove(tmp)
        raise RuntimeError(f"validation failed after trim: {err}")
    os.replace(tmp, out_path)  # atomic: a killed run never leaves a half .a3m
    return nseq


def verify_all(bundle, needed):
    msa_dir = os.path.join(bundle, "msa")
    missing, bad = [], []
    for name, seq in sorted(needed.items()):
        p = os.path.join(msa_dir, name + ".a3m")
        if not os.path.exists(p):
            missing.append(name)
            continue
        err = validate_a3m_file(p, seq)
        if err:
            bad.append((name, err))
    print(f"verified {len(needed) - len(missing) - len(bad)}/{len(needed)} MSAs in {msa_dir}")
    if missing:
        print(f"missing ({len(missing)}): " + ", ".join(missing[:10])
              + (" ..." if len(missing) > 10 else ""))
    if bad:
        print(f"invalid ({len(bad)}):")
        for name, err in bad[:10]:
            print(f"  {name}: {err}")
    return len(missing) == 0 and len(bad) == 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", default=".")
    ap.add_argument("--polite", type=float, default=3.0,
                    help="seconds between queries; it is a shared free service")
    ap.add_argument("--max-seqs", type=int, default=8192)
    ap.add_argument("--limit", type=int, default=0,
                    help="stop after fetching N pending chains (0 = all)")
    ap.add_argument("--verify", action="store_true",
                    help="validate existing .a3m files without fetching")
    args = ap.parse_args()

    bundle = os.path.abspath(args.bundle)
    msa_dir = os.path.join(bundle, "msa")
    os.makedirs(msa_dir, exist_ok=True)

    seqs = load_chains(bundle)
    if not seqs:
        sys.exit(f"no sequences found under {bundle}/fasta")

    # Shuffled decoys are deliberately folded without an MSA.
    needed = {k: v for k, v in seqs.items() if not k.startswith("neg_shuf_")}

    if args.verify:
        ok = verify_all(bundle, needed)
        sys.exit(0 if ok else 1)

    if requests is None:
        sys.exit("needs `requests`:  python3 -m pip install requests")

    pending = []
    for k, v in needed.items():
        p = os.path.join(msa_dir, k + ".a3m")
        if not os.path.exists(p) or validate_a3m_file(p, v) is not None:
            pending.append((k, v))

    if args.limit > 0:
        pending = pending[:args.limit]

    print(f"{len(seqs)} unique chains; {len(needed)} need an MSA "
          f"({len(seqs) - len(needed)} shuffled decoys use msa: empty)")
    print(f"{len(pending)} still to do\n", flush=True)

    failed = []
    for i, (name, seq) in enumerate(pending, 1):
        out = os.path.join(msa_dir, name + ".a3m")
        for attempt in range(5):
            try:
                n = fetch_one(name, seq, out, args.max_seqs)
                print(f"[{i}/{len(pending)}] {name}  {n} seqs", flush=True)
                break
            except Exception as exc:
                wait = 20 * (attempt + 1)
                print(f"[{i}/{len(pending)}] {name} failed ({exc}); "
                      f"retry {attempt + 1} in {wait}s", flush=True)
                time.sleep(wait)
        else:
            failed.append(name)
            print(f"GAVE UP: {name}", flush=True)
        time.sleep(args.polite)

    ok = verify_all(bundle, needed)
    if failed:
        print("no MSA for: " + ", ".join(failed))
        print("re-run this script; it will pick up only the missing ones")
        sys.exit(1)
    if args.limit > 0 and not ok:
        print("partial batch completed (--limit set)")
        return
    if not ok:
        sys.exit(1)
    print("complete — safe to rsync the bundle to the cluster")


if __name__ == "__main__":
    main()
