#!/usr/bin/env python3
"""MSA por proteina contra el servidor MMseqs2 publico de ColabFold.
Uso: 00b_msa_api.py <fasta> <dir_salida>
Reanudable: salta las cadenas que ya tienen .a3m. Respeta el limite del servidor."""
import sys, os, time, tarfile, io, requests

HOST = os.environ.get("MSA_SERVER", "https://api.colabfold.com")
MODE = os.environ.get("MSA_MODE", "env")   # env = UniRef30 + ColabFoldDB

def leer(fa):
    d={}; k=None
    for l in open(fa):
        if l.startswith(">"): k=l[1:].split()[0]; d[k]=[]
        elif k: d[k].append(l.strip())
    return {k:"".join(v) for k,v in d.items()}

def una(nombre, seq, out):
    q = f">{nombre}\n{seq}\n"
    r = requests.post(f"{HOST}/ticket/msa", data={"q": q, "mode": MODE}, timeout=120)
    r.raise_for_status(); tk = r.json()
    if tk.get("status") == "ERROR": raise RuntimeError(f"{nombre}: {tk}")
    tid = tk["id"]
    for _ in range(600):
        s = requests.get(f"{HOST}/ticket/{tid}", timeout=120).json()
        if s.get("status") in ("COMPLETE", "ERROR"): break
        time.sleep(5)
    if s.get("status") != "COMPLETE": raise RuntimeError(f"{nombre}: {s}")
    blob = requests.get(f"{HOST}/result/download/{tid}", timeout=600).content
    with tarfile.open(fileobj=io.BytesIO(blob)) as t:
        partes = [t.extractfile(m).read().decode() for m in t.getmembers() if m.name.endswith(".a3m")]
    with open(out, "w") as f: f.write("\n".join(partes))

def main():
    fa, od = sys.argv[1], sys.argv[2]
    os.makedirs(od, exist_ok=True)
    seqs = leer(fa); pend = [(k,v) for k,v in seqs.items() if not os.path.exists(f"{od}/{k}.a3m")]
    print(f"{len(seqs)} cadenas, {len(pend)} pendientes", flush=True)
    for i,(k,v) in enumerate(pend, 1):
        for intento in range(5):
            try:
                una(k, v, f"{od}/{k}.a3m"); print(f"[{i}/{len(pend)}] {k} ok", flush=True); break
            except Exception as e:
                print(f"[{i}/{len(pend)}] {k} fallo ({e}); reintento {intento+1}", flush=True)
                time.sleep(20*(intento+1))
        else:
            print(f"SIN MSA: {k}", flush=True)
        time.sleep(3)

if __name__ == "__main__": main()
