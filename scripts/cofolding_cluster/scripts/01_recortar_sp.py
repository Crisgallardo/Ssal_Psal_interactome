#!/usr/bin/env python3
"""Paso 1: quitar el peptido senal de las proteinas de P. salmonis.
Escribe secuencias/psal_chains.faa, que es lo que consumen los pasos 0 y 2.

Orden de preferencia:
  1. SignalP 6 instalado (`signalp6`)  -> sitio de corte propio, lo mejor
  2. DeepTMHMM via biolib (`biolib run DTU/DeepTMHMM`)
  3. Columna sp_referencia de tablas/psal_chains.csv (UniProt donde la hay,
     heuristica de von Heijne donde no) -> MENOS FIABLE, ver README
  4. --sin-recorte: copia las secuencias completas

Uso: 01_recortar_sp.py [--metodo auto|signalp6|tabla|sin-recorte]
"""
import os, sys, csv, subprocess, shutil, tempfile

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FULL = os.path.join(RAIZ, "secuencias", "psal_chains_full.faa")
SAL  = os.path.join(RAIZ, "secuencias", "psal_chains.faa")
TAB  = os.path.join(RAIZ, "tablas", "psal_chains.csv")

def leer_fasta(p):
    d={}; o=[]; k=None
    for l in open(p):
        if l.startswith(">"):
            k=l[1:].split()[0]; d[k]=["", l[1:].rstrip()]; o.append(k)
        elif k: d[k][0]+=l.strip()
    return d, o

def escribir(d, orden, cortes, metodo):
    with open(SAL,"w") as f:
        for k in orden:
            s, hdr = d[k]
            c = cortes.get(k, 0)
            mad = s[c:]
            f.write(f">{k} {hdr.split(' ',1)[1] if ' ' in hdr else ''} sp_cortado={c} metodo_sp={metodo}\n")
            for i in range(0,len(mad),60): f.write(mad[i:i+60]+"\n")
    print(f"escrito {SAL}: {len(orden)} cadenas, {sum(1 for v in cortes.values() if v)} con PS recortado")

def por_signalp6(d, orden):
    tmp = tempfile.mkdtemp()
    fin = os.path.join(tmp,"in.faa")
    with open(fin,"w") as f:
        for k in orden: f.write(f">{k}\n{d[k][0]}\n")
    subprocess.run(["signalp6","--fastafile",fin,"--organism","other",
                    "--output_dir",tmp,"--format","none","--mode","fast"], check=True)
    cortes={}
    pred=os.path.join(tmp,"prediction_results.txt")
    for l in open(pred):
        if l.startswith("#"): continue
        c=l.rstrip("\n").split("\t")
        if len(c)<3: continue
        nombre=c[0]
        cs=[x for x in c if x.startswith("CS pos:")]
        if cs:
            # "CS pos: 22-23. Pr: 0.98"
            pos=cs[0].split(":")[1].split("-")[0].strip()
            cortes[nombre]=int(pos)
    return cortes

def por_tabla():
    cortes={}
    for r in csv.DictReader(open(TAB)):
        v=r.get("sp_referencia") or "0"
        try: cortes[r["chain_id"]]=int(float(v))
        except ValueError: cortes[r["chain_id"]]=0
    return cortes

def main():
    metodo = "auto"
    if len(sys.argv)>1 and sys.argv[1].startswith("--metodo"):
        metodo = sys.argv[1].split("=",1)[1] if "=" in sys.argv[1] else sys.argv[2]
    elif len(sys.argv)>1 and sys.argv[1]=="--sin-recorte":
        metodo="sin-recorte"
    d, orden = leer_fasta(FULL)
    if metodo in ("auto","signalp6") and shutil.which("signalp6"):
        print("usando SignalP 6"); escribir(d, orden, por_signalp6(d,orden), "signalp6"); return
    if metodo=="signalp6":
        sys.exit("signalp6 no esta en el PATH")
    if metodo=="sin-recorte":
        print("sin recorte: se copian las secuencias completas")
        escribir(d, orden, {}, "ninguno"); return
    print("SignalP 6 no encontrado: se usa la columna sp_referencia de la tabla "
          "(UniProt donde la hay, heuristica donde no). Ver la seccion "
          "'Peptido senal del patogeno' del README.")
    escribir(d, orden, por_tabla(), "tabla_sp_referencia")

if __name__ == "__main__": main()
