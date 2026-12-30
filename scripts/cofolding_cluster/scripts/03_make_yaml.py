#!/usr/bin/env python3
"""Paso 3: un YAML de Boltz por par, con los MSA precalculados por proteina.
Uso: 02_make_yaml.py [primer_indice ultimo_indice]   (1-based, inclusive; sin args: todos)

Cada YAML referencia msa/<chain_id>.a3m, de modo que el MSA se calcula una vez
por cadena y no una vez por par. Las cadenas permutadas (neg_shuf_*) van con
msa: empty, porque una secuencia barajada no tiene homologos reales.
"""
import os, sys, csv

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SEQD = os.path.join(RAIZ, "secuencias")
YD   = os.path.join(RAIZ, "yaml")

def leer_fasta(p):
    d={}; k=None
    if not os.path.exists(p): return d
    for l in open(p):
        if l.startswith(">"): k=l[1:].split()[0]; d[k]=[]
        elif k: d[k].append(l.strip())
    return {k:"".join(v) for k,v in d.items()}

def main():
    seqs={}
    psal = os.path.join(SEQD,"psal_chains.faa")
    if not os.path.exists(psal):
        sys.exit("falta secuencias/psal_chains.faa: corre antes scripts/01_recortar_sp.py")
    for f in ["host_chains.faa","psal_chains.faa","negativos.faa"]:
        seqs.update(leer_fasta(os.path.join(SEQD,f)))
    pares=list(csv.DictReader(open(os.path.join(RAIZ,"tablas","pares.tsv")), delimiter="\t"))
    a,b = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv)>2 else (1, len(pares))
    os.makedirs(YD, exist_ok=True)
    hechos=0
    for p in pares[a-1:b]:
        ca, cb = p["chain_a"], p["chain_b"]
        if ca not in seqs or cb not in seqs:
            print("faltan secuencias para", p["pair_id"]); continue
        sub = os.path.join(YD, p["conjunto"]); os.makedirs(sub, exist_ok=True)
        out = os.path.join(sub, p["pair_id"]+".yaml")
        if os.path.exists(out): hechos+=1; continue
        filas=["version: 1","sequences:"]
        for letra, cid in (("A",ca),("B",cb)):
            msa = "empty" if cid.startswith("neg_shuf_") else f"../../msa/{cid}.a3m"
            filas += ["  - protein:", f"      id: {letra}",
                      f"      sequence: {seqs[cid]}", f"      msa: {msa}"]
        open(out,"w").write("\n".join(filas)+"\n")
        hechos+=1
    print(f"{hechos} YAML en {YD}")

if __name__ == "__main__": main()
