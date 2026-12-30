#!/usr/bin/env python3
"""Paso 5: juntar los confidence_*.json en una tabla y fijar el umbral de ipTM
con la distribucion nula de los pares negativos.
Uso: 05_recolectar.py [--salida resultados_cofolding.csv]
"""
import os, sys, json, glob, csv, statistics

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SAL = "resultados_cofolding.csv"
if "--salida" in sys.argv: SAL = sys.argv[sys.argv.index("--salida")+1]

pares = {r["pair_id"]: r for r in csv.DictReader(open(os.path.join(RAIZ,"tablas","pares.tsv")), delimiter="\t")}
filas=[]
for j in glob.glob(os.path.join(RAIZ,"resultados","*","*","**","confidence_*_model_*.json"), recursive=True):
    pid = os.path.basename(os.path.dirname(j))
    try: d = json.load(open(j))
    except Exception: continue
    p = pares.get(pid, {})
    filas.append(dict(pair_id=pid, chain_a=p.get("chain_a"), chain_b=p.get("chain_b"),
        conjunto=p.get("conjunto"), tokens=p.get("tokens"),
        iptm=d.get("iptm"), ptm=d.get("ptm"),
        confidence_score=d.get("confidence_score"),
        complex_plddt=d.get("complex_plddt"),
        complex_ipde=d.get("complex_ipde"),
        chains_ptm=json.dumps(d.get("chains_ptm")),
        pair_chains_iptm=json.dumps(d.get("pair_chains_iptm")),
        modelo=os.path.basename(j)))
if not filas: sys.exit("no se encontro ningun confidence_*.json bajo resultados/")
campos=list(filas[0].keys())
with open(SAL,"w",newline="") as f:
    w=csv.DictWriter(f, fieldnames=campos); w.writeheader(); w.writerows(filas)
print(f"{len(filas)} predicciones -> {SAL}")

neg=[float(r["iptm"]) for r in filas if r["conjunto"]=="negativo" and r["iptm"] is not None]
tam=[float(r["iptm"]) for r in filas if r["conjunto"]=="tamizaje" and r["iptm"] is not None]
if neg:
    neg.sort()
    def pct(v,q): 
        i=min(len(v)-1, max(0, int(round(q*(len(v)-1)))))
        return v[i]
    print(f"\nDistribucion nula de ipTM ({len(neg)} pares negativos):")
    print(f"  mediana {statistics.median(neg):.3f}  p90 {pct(neg,0.90):.3f}  "
          f"p95 {pct(neg,0.95):.3f}  p99 {pct(neg,0.99):.3f}  max {neg[-1]:.3f}")
    u = pct(neg,0.99)
    print(f"  umbral sugerido (p99 del nulo): ipTM > {u:.3f}")
    if tam:
        print(f"  pares de tamizaje por encima: {sum(1 for x in tam if x>u)} de {len(tam)}")
else:
    print("\nAun no hay pares negativos: el umbral no se puede fijar todavia.")
