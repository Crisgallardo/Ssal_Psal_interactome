#!/usr/bin/env python3
"""Step 4 — one row per finished run, appended atomically.

Safe to run while the array is still going: each row is a single write() of a
complete line to a file opened O_APPEND, and runs already present are skipped.

WHICH METRICS TO BELIEVE
------------------------
pDockQ is computed here, but do NOT threshold on it. It depends on interface
pLDDT and contact count only, saturates near 0.742, and can score high on
composition-shuffled negative decoys.

Threshold on the PAE-based columns instead:
    iptm_cross   cross-interface ipTM
    pdockq2      Zhu 2023, PAE-weighted
    ipsae        Dunbrack 2025 style
    pdockq       descriptive only

Usage:
    python3 scripts/collect_metrics.py --bundle .
"""
import argparse
import csv
import glob
import json
import math
import os
import sys

try:
    import numpy as np
except ImportError:
    sys.exit("needs numpy:  pip install numpy")

COLUMNS = [
    "run_id", "set", "tokens", "chain_a", "chain_b",
    "iptm", "iptm_cross", "ptm", "complex_plddt", "complex_ipde",
    "if_plddt", "n_contacts", "n_if_res", "min_pae_if", "mean_pae_if",
    "pdockq", "pdockq2", "ipsae", "flagged",
]


def parse_cif(path):
    """Heavy-atom coordinates per chain, with per-residue pLDDT from the
    B-factor column (where Boltz writes it)."""
    chains = {}
    with open(path) as fh:
        header, in_loop = [], False
        for line in fh:
            s = line.strip()
            if s.startswith("_atom_site."):
                header.append(s.split(".", 1)[1])
                in_loop = True
                continue
            if in_loop and (s.startswith("#") or s.startswith("loop_") or not s):
                if header and chains:
                    break
                in_loop = False
                header = []
                continue
            if not in_loop or not (s.startswith("ATOM") or s.startswith("HETATM")):
                continue
            f = s.split()
            if len(f) < len(header):
                continue
            rec = dict(zip(header, f))
            if rec.get("type_symbol", "") == "H":
                continue
            ch = rec.get("label_asym_id") or rec.get("auth_asym_id")
            try:
                xyz = (float(rec["Cartn_x"]), float(rec["Cartn_y"]), float(rec["Cartn_z"]))
                resi = int(rec.get("label_seq_id") or rec.get("auth_seq_id"))
                bfac = float(rec.get("B_iso_or_equiv", 0.0))
            except (KeyError, ValueError):
                continue
            c = chains.setdefault(ch, {"xyz": [], "resi": [], "plddt": {}})
            c["xyz"].append(xyz)
            c["resi"].append(resi)
            c["plddt"].setdefault(resi, bfac)
    for c in chains.values():
        c["xyz"] = np.asarray(c["xyz"], dtype=np.float32)
        c["resi"] = np.asarray(c["resi"], dtype=np.int32)
    # Boltz writes pLDDT on 0-100 in mmCIF B-factor, but normalize defensively
    # if an older/custom build emits 0-1 scores.
    all_plddt = [v for c in chains.values() for v in c["plddt"].values()]
    if all_plddt and max(all_plddt) <= 1.0:
        for c in chains.values():
            c["plddt"] = {r: v * 100.0 for r, v in c["plddt"].items()}
    return chains


def interface(chains, cutoff=8.0):
    """Heavy-atom contacts across the two chains, plus the residues involved."""
    ids = sorted(chains)
    if len(ids) != 2:
        return None
    a, b = chains[ids[0]], chains[ids[1]]
    if len(a["xyz"]) == 0 or len(b["xyz"]) == 0:
        return None
    n_contacts, res_a, res_b = 0, set(), set()
    step = 4000
    for i in range(0, len(a["xyz"]), step):
        blk = a["xyz"][i:i + step]
        d = np.linalg.norm(blk[:, None, :] - b["xyz"][None, :, :], axis=-1)
        hit = d < cutoff
        n_contacts += int(hit.sum())
        ia, ib = np.nonzero(hit)
        res_a.update(a["resi"][i:i + step][ia].tolist())
        res_b.update(b["resi"][ib].tolist())
    plddts = ([a["plddt"][r] for r in res_a if r in a["plddt"]]
              + [b["plddt"][r] for r in res_b if r in b["plddt"]])
    return {
        "n_contacts": n_contacts,
        "res_a": sorted(res_a),
        "res_b": sorted(res_b),
        "n_if_res": len(res_a) + len(res_b),
        "if_plddt": float(np.mean(plddts)) if plddts else float("nan"),
        "len_a": int(a["resi"].max()) if len(a["resi"]) else 0,
        "len_b": int(b["resi"].max()) if len(b["resi"]) else 0,
    }


def pdockq(if_plddt, n_contacts):
    """Bryant 2022. Descriptive only."""
    if not n_contacts or if_plddt != if_plddt:
        return 0.0
    x = if_plddt * math.log(n_contacts)
    return 0.724 / (1 + math.exp(-0.052 * (x - 152.611))) + 0.018


def pdockq2(if_plddt, pae_if):
    """Zhu 2023: pDockQ weighted by the PAE of the interface pairs."""
    if pae_if is None or len(pae_if) == 0 or if_plddt != if_plddt:
        return 0.0
    d0 = 10.0
    w = float(np.mean(1.0 / (1.0 + (np.asarray(pae_if) / d0) ** 2)))
    x = if_plddt * w
    return 1.31 / (1 + math.exp(-0.075 * (x - 84.733))) + 0.005


def ipsae(pae, len_a, len_b, cutoff=10.0):
    """Dunbrack 2025 style: pTM-like sum over cross-chain residue pairs with
    PAE below cutoff, reporting the higher of the two directions."""
    if pae is None:
        return 0.0
    n = len_a + len_b
    if pae.shape[0] < n or len_a == 0 or len_b == 0:
        return 0.0
    best = 0.0
    for _block, (lo1, hi1, lo2, hi2) in (
            ("a->b", (0, len_a, len_a, n)),
            ("b->a", (len_a, n, 0, len_a))):
        sub = pae[lo1:hi1, lo2:hi2]
        mask = sub < cutoff
        per_res = []
        for i in range(sub.shape[0]):
            sel = sub[i][mask[i]]
            if sel.size == 0:
                continue
            n0 = max(sel.size, 19)
            d0 = max(1.0, 1.24 * (n0 - 15) ** (1.0 / 3.0) - 1.8)
            per_res.append(float(np.mean(1.0 / (1.0 + (sel / d0) ** 2))))
        if per_res:
            best = max(best, max(per_res))
    return best


def cross_iptm(conf):
    """Mean of the off-diagonal pair_chains_iptm entries."""
    pci = conf.get("pair_chains_iptm")
    if not isinstance(pci, dict):
        return None
    vals = []
    for i, row in pci.items():
        if not isinstance(row, dict):
            continue
        for j, v in row.items():
            if str(i) != str(j) and isinstance(v, (int, float)):
                vals.append(float(v))
    return float(np.mean(vals)) if vals else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", default=".")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    bundle = os.path.abspath(args.bundle)
    out_path = args.out or os.path.join(bundle, "results", "metrics.tsv")

    meta = {}
    man = os.path.join(bundle, "manifest", "pair_manifest.tsv")
    if os.path.exists(man):
        with open(man) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                meta[r["pair_id"]] = r

    seen = set()
    if os.path.exists(out_path):
        with open(out_path) as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            seen = {r["run_id"] for r in rd if r.get("run_id")}
    else:
        with open(out_path, "w") as fh:
            fh.write("\t".join(COLUMNS) + "\n")

    cifs = sorted(glob.glob(os.path.join(bundle, "results", "cif", "*.cif")))
    todo = [c for c in cifs if os.path.basename(c)[:-4] not in seen]
    print(f"{len(cifs)} structures, {len(seen)} already in table, {len(todo)} to do")

    fd = os.open(out_path, os.O_WRONLY | os.O_APPEND)
    added = 0
    for cif in todo:
        uid = os.path.basename(cif)[:-4]
        conf_p = os.path.join(bundle, "results", "confidence", uid + ".json")
        if not os.path.exists(conf_p):
            continue
        try:
            with open(conf_p) as fh:
                conf = json.load(fh)
        except json.JSONDecodeError:
            continue

        pae = None
        pae_p = os.path.join(bundle, "results", "pae", uid + ".npz")
        if os.path.exists(pae_p):
            try:
                z = np.load(pae_p)
                pae = z[z.files[0]].astype(np.float32)
                if pae.ndim == 3:
                    pae = pae[0]
            except Exception:
                pae = None

        try:
            iface = interface(parse_cif(cif))
        except Exception as exc:
            print(f"  {uid}: could not parse structure ({exc})")
            continue
        if iface is None:
            continue

        pae_if = None
        if pae is not None and iface["res_a"] and iface["res_b"]:
            la = iface["len_a"]
            ia = [r - 1 for r in iface["res_a"] if 0 < r <= la]
            ib = [la + r - 1 for r in iface["res_b"] if 0 < r <= iface["len_b"]]
            ia = [i for i in ia if i < pae.shape[0]]
            ib = [i for i in ib if i < pae.shape[0]]
            if ia and ib:
                blk = pae[np.ix_(ia, ib)]
                pae_if = np.concatenate([blk.ravel(), pae[np.ix_(ib, ia)].ravel()])

        row = {
            "run_id": uid,
            "set": meta.get(uid, {}).get("conjunto", ""),
            "tokens": meta.get(uid, {}).get("tokens", ""),
            "chain_a": meta.get(uid, {}).get("chain_a", ""),
            "chain_b": meta.get(uid, {}).get("chain_b", ""),
            "iptm": conf.get("iptm"),
            "iptm_cross": cross_iptm(conf),
            "ptm": conf.get("ptm"),
            "complex_plddt": conf.get("complex_plddt"),
            "complex_ipde": conf.get("complex_ipde"),
            "if_plddt": round(iface["if_plddt"], 3) if iface["if_plddt"] == iface["if_plddt"] else "",
            "n_contacts": iface["n_contacts"],
            "n_if_res": iface["n_if_res"],
            "min_pae_if": round(float(np.min(pae_if)), 3) if pae_if is not None and len(pae_if) else "",
            "mean_pae_if": round(float(np.mean(pae_if)), 3) if pae_if is not None and len(pae_if) else "",
            "pdockq": round(pdockq(iface["if_plddt"], iface["n_contacts"]), 4),
            "pdockq2": round(pdockq2(iface["if_plddt"], pae_if), 4),
            "ipsae": round(ipsae(pae, iface["len_a"], iface["len_b"]), 4),
            "flagged": "reduced_msa" if os.path.exists(
                os.path.join(bundle, "results", "flags", uid + ".txt")) else "",
        }
        line = "\t".join("" if row[c] is None else str(row[c]) for c in COLUMNS) + "\n"
        os.write(fd, line.encode())      # one atomic append
        added += 1
    os.close(fd)
    print(f"appended {added} rows -> {out_path}")

    with open(out_path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    rows = [r for r in rows if not r.get("flagged")]
    neg = [r for r in rows if r["set"] == "negativo"]
    scr = [r for r in rows if r["set"] == "tamizaje"]
    if len(neg) < 30:
        print(f"\n{len(neg)} control runs so far — too few to set a threshold yet.")
        return

    print(f"\nnull distribution from {len(neg)} control pairs "
          f"(excluding any flagged run):")
    for col in ("iptm_cross", "pdockq2", "ipsae", "pdockq"):
        vals = sorted(float(r[col]) for r in neg if r[col] not in ("", "None"))
        if not vals:
            continue

        def pct(q):
            return vals[min(len(vals) - 1, max(0, int(round(q * (len(vals) - 1)))))]

        note = "   <- descriptive only, saturates" if col == "pdockq" else ""
        print(f"  {col:11s} median {pct(.5):.3f}  p95 {pct(.95):.3f}  "
              f"p99 {pct(.99):.3f}  max {vals[-1]:.3f}{note}")
        if scr and col != "pdockq":
            thr = pct(.99)
            n = sum(1 for r in scr
                    if r[col] not in ("", "None") and float(r[col]) > thr)
            print(f"              screening pairs above p99: {n} / {len(scr)}")


if __name__ == "__main__":
    main()
