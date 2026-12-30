#!/usr/bin/env python3
# Claude Science — the python cells of one conversation, exported 2026-12-28 20:37 UTC
# assembled by Claude Science from its record of each cell (the cell's code as read back after it ran) — the code that RAN, nothing re-derived but for ACCOUNT-ID-REMOVED, which stands for an account's folder in a path, and for a cell marked kept, which stands indented inside try/except and ends with the statement that failed; run it top to bottom in one interpreter

# ── cell 1 · run_yta4cey9y7hva563f1evw23b66 · succeeded ─────────────────────────────────────────────
import gzip, os, glob
base="/mnt/user-data/uploads/Soluscell_data"
samples={"01_Ctrl":"INCA2001_01_Ctrl/counts_matrix/matrix_filtered",
         "02_AB":"INCA2001_02_AB/counts_matrix/filtered_matrix",
         "03_B":"INCA2001_03_B/counts_matrix/filtered_matrix"}
for s,p in samples.items():
    d=os.path.join(base,p)
    with gzip.open(os.path.join(d,"features.tsv.gz"),"rt") as f:
        feats=[l.rstrip("\n") for l in f]
    with gzip.open(os.path.join(d,"barcodes.tsv.gz"),"rt") as f:
        bcs=[l.strip() for l in f]
    with gzip.open(os.path.join(d,"matrix.mtx.gz"),"rt") as f:
        hdr=[next(f).rstrip() for _ in range(4)]
    print("==",s)
    print(" features:",len(feats),"| barcodes:",len(bcs))
    print(" feat[:3]:",feats[:3])
    print(" bc[:2]:",bcs[:2])
    print(" mtx hdr:",hdr)
print("\nfeatures identicos entre muestras?")
fs={}
for s,p in samples.items():
    with gzip.open(os.path.join(base,p,"features.tsv.gz"),"rt") as f:
        fs[s]=[l.rstrip("\n") for l in f]
print({s:len(v) for s,v in fs.items()}, fs["01_Ctrl"]==fs["02_AB"]==fs["03_B"])

# ── cell 2 · run_ywwwdcbf5xv97jya1d8xdh0rb5 · succeeded ─────────────────────────────────────────────
import gzip,re,os,collections,html
base="/mnt/user-data/uploads/Soluscell_data"
with gzip.open(base+"/INCA2001_01_Ctrl/counts_matrix/matrix_filtered/features.tsv.gz","rt") as f:
    feats=[l.rstrip("\n").split("\t") for l in f]
ids=[a[0] for a in feats]; names=[a[1] for a in feats]
print("ejemplos id/nombre distintos:", [(a,b) for a,b in zip(ids,names) if a!=b][:5])
pref=collections.Counter(re.sub(r'\d+$','',i.replace("gene-",""))[:12] for i in ids)
print("prefijos mas comunes:", pref.most_common(8))
print("con prefijo LOC:", sum(1 for i in ids if "LOC" in i))
print("sin KEF54:", sum(1 for i in ids if "KEF54" not in i))
print("ejemplos sin KEF54:", [i for i in ids if "KEF54" not in i][:15])
# tipos sufijo
suf=collections.Counter(re.match(r'gene-KEF54_([a-z]+)',i).group(1) for i in ids if re.match(r'gene-KEF54_([a-z]+)',i))
print("sufijos:",suf.most_common())

for s,fn in [("01_Ctrl","INCA2001_01_Ctrl/INCA2001-01_added_sequencing_SolusCell_report.html"),
             ("02_AB","INCA2001_02_AB/INCA2001-02_added_sequencing_SolusCell_report.html"),
             ("03_B","INCA2001_03_B/INCA2001-03_added_sequencing_SolusCell_report.html")]:
    raw=open(os.path.join(base,fn),encoding="utf-8",errors="replace").read()
    txt=re.sub(r'<script.*?</script>|<style.*?</style>','',raw,flags=re.S)
    txt=html.unescape(re.sub(r'<[^>]+>',' ',txt))
    txt=re.sub(r'\s+',' ',txt)
    print("\n=====",s,"len_html",len(raw))
    print(txt[:2500])

# ── cell 3 · run_qbzccxt72qw0c9rvv67pfhbxh9 · succeeded ─────────────────────────────────────────────
import gzip,os,numpy as np,pandas as pd,scipy.io as sio,scipy.sparse as sp,re
base="/mnt/user-data/uploads/Soluscell_data"
samples={"01_Ctrl":"INCA2001_01_Ctrl/counts_matrix/matrix_filtered",
         "02_AB":"INCA2001_02_AB/counts_matrix/filtered_matrix",
         "03_B":"INCA2001_03_B/counts_matrix/filtered_matrix"}
dat={}
for s,p in samples.items():
    d=os.path.join(base,p)
    with gzip.open(d+"/matrix.mtx.gz","rb") as f:
        M=sio.mmread(f).tocsc()   # genes x cells
    with gzip.open(d+"/features.tsv.gz","rt") as f:
        ids=[l.split("\t")[0] for l in f]
    dat[s]=(M,ids)
    umi=np.asarray(M.sum(0)).ravel(); gen=np.asarray((M>0).sum(0)).ravel()
    print(f"== {s}: celulas={M.shape[1]} genes={M.shape[0]} nnz={M.nnz}")
    print("   UMI/cel  mediana %.0f  q10 %.0f  q90 %.0f  min %.0f  max %.0f"%(np.median(umi),*np.percentile(umi,[10,90]),umi.min(),umi.max()))
    print("   genes/cel mediana %.0f  q10 %.0f  q90 %.0f"%(np.median(gen),*np.percentile(gen,[10,90])))
    print("   celulas con <200 genes: %d (%.1f%%)"%( (gen<200).sum(), 100*(gen<200).mean()))
    print("   celulas con <500 UMI: %d (%.1f%%)"%( (umi<500).sum(), 100*(umi<500).mean()))
    print("   genes detectados en >=3 cel:", int(((M>0).sum(1)>=3).sum()))
# IDs del panel de receptores
rec=pd.read_csv("/mnt/project-files/paso3/fasta/ssalar_receptores_ids.csv")
print("\nreceptores_ids.csv cols:", list(rec.columns)); print(rec.head(3).to_string())
ids=set(dat["01_Ctrl"][1])
print("\nejemplo ids matriz:", list(ids)[:5])

# ── cell 4 · run_mt6yjcqd5gp95gj5pnx3qxhpzq · succeeded ─────────────────────────────────────────────
import pandas as pd,re,numpy as np
ids=dat["01_Ctrl"][1]
sym=[i[5:] if i.startswith("gene-") else i for i in ids]
low={s.lower():s for s in sym}
print("total simbolos:",len(sym),"| no-LOC:",sum(1 for s in sym if not s.startswith("LOC")))
# mitocondriales
mt=[s for s in sym if re.fullmatch(r'(nd[1-6]l?|nd4l|cox[1-3]|cytb|atp[68]|rrnl|rrns|mt-.*|COX[1-3]|ND[1-6])',s,flags=re.I)]
print("candidatos mito:",mt)
# receptores
rec=pd.read_csv("/mnt/project-files/paso3/fasta/ssalar_receptores_ids.csv")
t0=pd.read_csv("/mnt/project-files/paso2/receptores_tier0.csv")
print("\ntier0 cols:",list(t0.columns)); print(t0.head(3).to_string())
def match(genes):
    hit,miss=[],[]
    for g in genes:
        g=str(g); cands=set()
        for c in [g, g.replace("Sasa-",""), g.split("_")[0]]:
            c=c.lower()
            if c in low: cands.add(low[c])
        (hit if cands else miss).append((g,sorted(cands)))
    return hit,miss
h,m=match(rec["gen"].dropna().unique())
print(f"\nreceptores curados: {len(rec['gen'].dropna().unique())} simbolos unicos -> {len(h)} con match exacto, {len(m)} sin match")
print("sin match (20):",[x[0] for x in m][:20])
print("con match (10):",h[:10])

# ── cell 5 · run_kwn5dxfm2gcpwf61dn1apm2rsr · succeeded ─────────────────────────────────────────────
import numpy as np
for s,(M,ids) in dat.items():
    tot=np.asarray(M.sum(1)).ravel(); o=np.argsort(-tot)[:12]
    print(s, "top:", [(ids[i].replace("gene-",""), round(100*tot[i]/tot.sum(),2)) for i in o])
print()
mk=["hba","hbb","hbaa","cd3e","cd4","cd8a","igm","ighm","mpx","mpo","lyz","mfap4","marco","cd79a","pax5","gata1","spi1","epcam","ptprc","csf1r","irf8","tnfa","il1b","mmp9","ighd","jchain","c3","cfb","sla","cd37","itgb2","cxcr4","prg4","col1a1","gata2","runx1","tal1","klf1","alas2","slc4a1","hmox1","elane","cebpa","mcm2"]
low={ (i[5:] if i.startswith("gene-") else i).lower(): i for i in dat["01_Ctrl"][1]}
print("marcadores presentes:", [m for m in mk if m in low])
print("marcadores ausentes:", [m for m in mk if m not in low])

# ── cell 6 · run_kdjvyya1r3rv0fm8prhymxn2km · succeeded ─────────────────────────────────────────────
import pandas as pd, numpy as np, os, shutil
rows=[]
rep={"01_Ctrl":dict(nombre="INCA2001-01_added_sequencing",reads=598972693,bc_val=86.08,map_gen=80.19,map_genes=56.65,sat=80.66,cel_rep=7224,umi_med_rep=884,gen_med_rep=577,genes_tot=36490,clusters=7),
     "02_AB":dict(nombre="INCA2001-02_added_sequencing",reads=559062135,bc_val=87.16,map_gen=84.05,map_genes=59.16,sat=79.00,cel_rep=1459,umi_med_rep=2403,gen_med_rep=1720,genes_tot=36108,clusters=5),
     "03_B":dict(nombre="INCA2001-03_added_sequencing",reads=675745934,bc_val=86.32,map_gen=79.59,map_genes=55.90,sat=87.16,cel_rep=5905,umi_med_rep=742,gen_med_rep=522,genes_tot=36293,clusters=6)}
for s,(M,ids) in dat.items():
    umi=np.asarray(M.sum(0)).ravel(); gen=np.asarray((M>0).sum(0)).ravel()
    r=dict(muestra=s, **rep[s])
    r.update(celulas_matriz=M.shape[1], umi_mediana_matriz=float(np.median(umi)), umi_min=float(umi.min()),
             genes_mediana_matriz=float(np.median(gen)), genes_q10=float(np.percentile(gen,10)),
             genes_detectados_3cel=int(((M>0).sum(1)>=3).sum()))
    rows.append(r)
qc=pd.DataFrame(rows)
qc.to_csv("qc_resumen_muestras.csv",index=False)
print(qc.T.to_string())

md = """# Inventario y control de calidad — single-cell de riñón cefálico (INCA2001)

Fuente: el disco externo del laboratorio (SolusCell_INCA2001/Soluscell_data), tres carpetas de muestra.
Analizado a partir de las matrices **filtradas** (`counts_matrix/*filtered*`) y de los reportes HTML del proveedor (SolusCell, "Quality Control Report v.3.0").

## 1. Qué hay

| Carpeta | FASTQ | Matriz cruda | Matriz filtrada | RDS agrupado | Marcadores | Reporte HTML |
|---|---|---|---|---|---|---|
| INCA2001_01_Ctrl | 4 (R1/R2 × 2 corridas, ~79 GB) | sí | sí | 418 MB | 5 rangos | sí |
| INCA2001_02_AB | 4 (~74 GB) | sí | sí | 180 MB | 5 rangos | sí |
| INCA2001_03_B | 4 (~92 GB) | sí | sí | 331 MB | 5 rangos | sí |

- Plataforma: **no es 10x**. Los códigos de barras son tripletes de 9+9+9 nt (`CAGTCTTCG_AACGCTAGT_AACAAGTGG`), es decir indexación combinatoria tipo split-pool; hay FASTQ adicionales de "beads" por muestra.
- Referencia usada por el proveedor: **GCF_965601325.1_fSalSal1** con anotación `genomic.agat_utr.cellranger.gtf`. No es Ssal_v3.1, que es la que usamos en el paso 2 del screening.
- Matriz: 86.216 features idénticas en las tres muestras. De ellas 59.475 son identificadores `LOC…` sin símbolo, ~3.200 pseudogenes AGAT y ~22.000 tRNA; sólo ~26.700 tienen símbolo.

## 2. Calidad de secuenciación (reporte del proveedor)

| Métrica | 01_Ctrl | 02_AB | 03_B |
|---|---|---|---|
| Lecturas | 599,0 M | 559,1 M | 675,7 M |
| Barcodes válidos | 86,1 % | 87,2 % | 86,3 % |
| Mapeo al genoma | 80,2 % | 84,1 % | 79,6 % |
| Mapeo a genes | 56,7 % | 59,2 % | 55,9 % |
| Saturación | 80,7 % | 79,0 % | 87,2 % |
| Células estimadas | 7.224 | 1.459 | 5.905 |
| UMI mediana/célula | 884 | 2.403 | 742 |
| Genes mediana/célula | 577 | 1.720 | 522 |

Mapeo y barcodes son normales. **La profundidad es baja**: con 522–884 UMI medianos en 01 y 03 se detecta bien lo abundante (hemoglobinas, lisozima, MHC-I), pero los receptores de baja expresión quedan por debajo del límite de detección en la mayoría de las células.

## 3. Calidad recalculada sobre las matrices filtradas

| Métrica | 01_Ctrl | 02_AB | 03_B |
|---|---|---|---|
| Códigos de barras en la matriz | 22.669 | 3.895 | 23.275 |
| UMI mediana | 973 | 2.492 | 865 |
| UMI mínimo | 686 | 1.679 | 561 |
| Genes mediana | 608 | 1.664 | 580 |
| Genes p10 | 470 | 1.211 | 420 |
| Genes en ≥3 células | 37.853 | 37.478 | 38.252 |

La matriz filtrada trae **3 veces más códigos de barras que células estimadas** (22.669 frente a 7.224 en 01). El corte aplicado es sólo un mínimo de UMI, así que una parte de esos barcodes es fondo ambiental; el RDS agrupado usa el conjunto menor. Para nuestro análisis hay que rehacer la llamada de células, no tomar la matriz filtrada tal cual.

## 4. Tres problemas que bloquean el uso directo

1. **La anotación de tipos celulares del proveedor es de plantas.** Los tipos predichos son *Root Epidermis*, *Pericycle*, *Columella Root Cap*, *Companion Cell*, *Meristematic Cell*: una base de marcadores vegetales aplicada a riñón cefálico de salmón. Ninguna de las anotaciones de los reportes ni de los RDS sirve; hay que anotar de nuevo con marcadores de teleósteos.
2. **No hay genes mitocondriales en la anotación.** Ningún `nd1–nd6`, `cox1–3`, `cytb` ni `atp6/8`. No se puede usar el porcentaje mitocondrial como criterio de calidad; habrá que sustituirlo por fracción ribosomal y detección de dobletes.
3. **El gen `zpld1a-2` se lleva el 9,2–9,6 % de todos los UMI** en las tres muestras, y entre los 12 genes más expresados aparecen pseudogenes AGAT (`KEF54_p*`) y rRNA (`KEF54_r01`). Hay que revisar si es contaminación o un artefacto de la anotación AGAT antes de normalizar.

## 5. Compatibilidad con el panel de receptores

De los 197 símbolos únicos del panel curado, **154 coinciden exactamente** con un símbolo de la matriz. Los 43 restantes son nombres de proteína de UniProt o parálogos (`UBA`, `Sasa-UGA`, `Mhc-Sasa`, `tlr22a`, `TLR8b1`, `CO6`, `ITB1`): requieren un mapeo por identificador, no por símbolo. Además, como la referencia es fSalSal1 y el panel se curó sobre Ssal_v3.1, conviene construir una tabla de equivalencias LOC ↔ símbolo ↔ UniProt desde el GTF/NCBI antes de filtrar por expresión.

## 6. Etiquetas de las muestras

Las carpetas son `01_Ctrl`, `02_AB` y `03_B`, y las tres tienen datos completos. Eso no cuadra con lo registrado en el proyecto (genogrupo A, mezcla A+B y control, con el genogrupo B fallido). Hace falta confirmar qué condición es cada muestra antes de cualquier comparación entre grupos.
"""
open("REPORT.md","w").write(md)
os.makedirs("/mnt/project-files/paso4",exist_ok=True)
shutil.copy("REPORT.md","/mnt/project-files/paso4/inventario_qc_singlecell.md")
shutil.copy("qc_resumen_muestras.csv","/mnt/project-files/paso4/qc_resumen_muestras.csv")
print(os.listdir("/mnt/project-files/paso4"))

# ── cell 7 · run_mfa711nrjx023q7ax7hbctbwwh · succeeded ─────────────────────────────────────────────
import os, urllib.request, gzip, pandas as pd, json, io
os.makedirs(".cache",exist_ok=True)
url="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/965/601/325/GCF_965601325.1_fSalSal1/GCF_965601325.1_fSalSal1_feature_table.txt.gz"
dst=".cache/fSalSal1_feature_table.txt.gz"
if not os.path.exists(dst):
    urllib.request.urlretrieve(url,dst)
print("bytes:",os.path.getsize(dst))
ft=pd.read_csv(dst,sep="\t",low_memory=False)
print(ft.columns.tolist())
g=ft[ft["# feature"]=="gene"][["symbol","GeneID","locus_tag","name","class"]].drop_duplicates()
print("genes en feature table:",len(g)); print(g.head(3).to_string())

# ── cell 8 · run_7fm8rht8a5trf3q7dvb5c21cj8 · succeeded ─────────────────────────────────────────────
import urllib.request, urllib.parse, json, pandas as pd, time, numpy as np
rc=pd.read_csv("/mnt/project-files/paso2/receptores_curados.csv")
print(rc.columns.tolist(), len(rc))
accs=rc["Entry"].dropna().unique().tolist(); print("accesiones:",len(accs))
rows=[]
for i in range(0,len(accs),40):
    q=" OR ".join(f"accession:{a}" for a in accs[i:i+40])
    u="https://rest.uniprot.org/uniprotkb/search?"+urllib.parse.urlencode(
        {"query":q,"fields":"accession,gene_names,xref_geneid,protein_name","format":"json","size":500})
    d=json.load(urllib.request.urlopen(u,timeout=60))
    for r in d["results"]:
        gids=[x["id"] for x in r.get("uniProtKBCrossReferences",[]) if x["database"]=="GeneID"]
        gn=[]
        for g in r.get("genes",[]):
            if "geneName" in g: gn.append(g["geneName"]["value"])
            gn+= [s["value"] for s in g.get("synonyms",[])]
        rows.append(dict(Entry=r["primaryAccession"], uniprot_genes=";".join(gn), geneids=";".join(gids)))
    time.sleep(0.2)
up=pd.DataFrame(rows); print("recuperados de UniProt:",len(up), "| con GeneID:",(up.geneids!="").sum())
up.to_csv(".cache/uniprot_receptores.csv",index=False)
print(up.head(5).to_string())

# ── cell 9 · run_5e9r7rym0k2k08nm5ap3avgbs3 · succeeded ─────────────────────────────────────────────
import pandas as pd, numpy as np, re
ft=pd.read_csv(".cache/fSalSal1_feature_table.txt.gz",sep="\t",low_memory=False)
g=ft[ft["# feature"]=="gene"][["symbol","GeneID","name","class"]].drop_duplicates("GeneID")
g["GeneID"]=g["GeneID"].astype(str)
by_gid=dict(zip(g.GeneID,g.symbol))
by_sym={str(s).lower():s for s in g.symbol.dropna()}
mat=set(s[5:] if s.startswith("gene-") else s for s in dat["01_Ctrl"][1])
rc=pd.read_csv("/mnt/project-files/paso2/receptores_curados.csv")
t0=set(pd.read_csv("/mnt/project-files/paso2/receptores_tier0.csv")["Entry"])
up=pd.read_csv(".cache/uniprot_receptores.csv").fillna("")
rc=rc.merge(up,on="Entry",how="left").fillna("")

out=[]
for _,r in rc.iterrows():
    sym=None; via=None
    for gid in str(r.geneids).split(";"):
        if gid and gid in by_gid:
            sym=by_gid[gid]; via="GeneID"; break
    if sym is None:
        cands=[r["gen"]]+str(r.uniprot_genes).split(";")
        for c in cands:
            c=str(c).strip().lower().replace("sasa-","")
            if c and c in by_sym:
                sym=by_sym[c]; via="simbolo"; break
    en_matriz = bool(sym) and sym in mat
    out.append(dict(Entry=r.Entry, gen=r["gen"], proteina=r.proteina, familia=r.familia,
                    tier0=r.Entry in t0, simbolo_fsalsal1=sym or "", via=via or "",
                    feature_matriz=("gene-"+sym) if en_matriz else ""))
mp=pd.DataFrame(out)
print("receptores:",len(mp))
print("con feature en la matriz:",(mp.feature_matriz!="").sum())
print("  por GeneID:",(mp.via=="GeneID").sum()," por simbolo:",(mp.via=="simbolo").sum())
print("tier-0 mapeados: %d de %d"%(((mp.tier0)&(mp.feature_matriz!="")).sum(), mp.tier0.sum()))
print("\nsin mapear por familia:"); print(mp[mp.feature_matriz==""].familia.value_counts().to_string())
print("\nsin mapear (ejemplos):"); print(mp[mp.feature_matriz==""][["Entry","gen","proteina","familia"]].head(15).to_string())
mp.to_csv("mapeo_receptores_fsalsal1.csv",index=False)

# ── cell 10 · run_1abpa9qt2ffs3ckjxtwma2676n · succeeded ────────────────────────────────────────────
import gzip, os, numpy as np, scipy.io as sio, scipy.sparse as sp
base="/mnt/user-data/uploads/Soluscell_data"
raw={"01_Ctrl":"INCA2001_01_Ctrl/counts_matrix/raw_matrix",
     "02_AB":"INCA2001_02_AB/counts_matrix/raw_matrix",
     "03_B":"INCA2001_03_B/counts_matrix/raw_matrix"}
rep_cells={"01_Ctrl":7224,"02_AB":1459,"03_B":5905}
filt_n={"01_Ctrl":22669,"02_AB":3895,"03_B":23275}
RAW={}
for s,p in raw.items():
    d=os.path.join(base,p)
    bcf=[f for f in os.listdir(d) if f.startswith("barcodes")][0]
    with gzip.open(os.path.join(d,bcf),"rt") as f: bcs=[l.strip() for l in f]
    with gzip.open(os.path.join(d,"matrix.mtx.gz"),"rb") as f: M=sp.csc_matrix(sio.mmread(f))
    umi=np.asarray(M.sum(0)).ravel(); gen=np.asarray((M>0).sum(0)).ravel()
    RAW[s]=dict(M=M,bcs=np.array(bcs),umi=umi,gen=gen)
    srt=np.sort(umi)[::-1]
    print(f"== {s}: barcodes crudos={len(bcs)} | UMI total={umi.sum():,.0f}")
    for n in [500,1000,rep_cells[s],filt_n[s],50000]:
        if n<len(srt): print(f"   rango {n:>6}: UMI={srt[n-1]:.0f}")
    for thr in [100,200,500,1000]:
        print(f"   barcodes con >={thr} UMI: {(umi>=thr).sum():,} | con >={thr//2} genes: {(gen>=thr//2).sum():,}")
    print(f"   UMI en los {rep_cells[s]} mejores barcodes: {100*srt[:rep_cells[s]].sum()/umi.sum():.1f}% del total")
    print(f"   UMI en los {filt_n[s]} mejores: {100*srt[:filt_n[s]].sum()/umi.sum():.1f}%")

# ── cell 11 · run_rsn792fmhhhezjqawnw49ae3rm · succeeded ────────────────────────────────────────────
import numpy as np
ids=[i[5:] if i.startswith("gene-") else i for i in dat["01_Ctrl"][1]]
ids=np.array(ids)
CELLS={}
for s,R in RAW.items():
    umi=R["umi"]; srt=np.sort(umi)[::-1]
    k=np.arange(1,len(srt)+1)
    m=srt>0
    x=np.log10(k[m]); y=np.log10(srt[m])
    # inflexion: minimo de la pendiente suavizada entre rangos 100 y 100000
    lo,hi=np.searchsorted(x,2),np.searchsorted(x,5)
    w=201
    ys=np.convolve(y,np.ones(w)/w,mode="same")
    sl=np.gradient(ys,x)
    j=lo+np.argmin(sl[lo:hi])
    n_inf=int(round(10**x[j])); u_inf=srt[n_inf-1]
    print(f"== {s}: inflexion en rango {n_inf} (UMI {u_inf:.0f}); pendiente min {sl[j]:.2f}")
    # ambiente: perfil de barcodes 10-100 UMI
    amb_mask=(umi>=10)&(umi<100)
    amb=np.asarray(R["M"][:,amb_mask].sum(1)).ravel().astype(float); amb/=amb.sum()
    top=np.argsort(-amb)[:10]
    print("   perfil ambiental top:", [(ids[i],round(100*amb[i],2)) for i in top])
    sel=np.argsort(-umi)[:n_inf]
    prof=np.asarray(R["M"][:,sel].sum(1)).ravel().astype(float); prof/=prof.sum()
    print("   correlacion celulas vs ambiente (log):", round(float(np.corrcoef(np.log1p(prof*1e4),np.log1p(amb*1e4))[0,1]),3))
    print("   %% UMI de celulas en los 10 genes ambientales top:", round(100*prof[top].sum(),1))
    CELLS[s]=dict(n=n_inf,umi_cut=float(u_inf),sel=sel,amb=amb)

# ── cell 12 · run_0hp9wmp0ypdz5snkqmb5be0j3x · succeeded ────────────────────────────────────────────
import scanpy as sc, anndata as ad, numpy as np, pandas as pd, scipy.sparse as sp, re
sc.settings.verbosity=1
M,fid=dat["02_AB"]
sym=np.array([i[5:] if i.startswith("gene-") else i for i in fid])
drop=np.array([bool(re.match(r'(trna|KEF54_[rp])',s)) or s=="zpld1a-2" for s in sym])
print("features excluidos (tRNA/rRNA/pseudogen/zpld1a-2):",drop.sum())
A=ad.AnnData(sp.csr_matrix(M[~drop,:].T.astype(np.float32)))
A.var_names=sym[~drop]; A.var_names_make_unique()
A.obs["muestra"]="02_AB"
sc.pp.filter_cells(A,min_genes=300); sc.pp.filter_genes(A,min_cells=3)
print(A.shape)
A.layers["counts"]=A.X.copy()
sc.pp.normalize_total(A,target_sum=1e4); sc.pp.log1p(A)
sc.pp.highly_variable_genes(A,n_top_genes=2000)
sc.pp.pca(A,n_comps=30,mask_var="highly_variable")
sc.pp.neighbors(A,n_neighbors=15)
sc.tl.leiden(A,resolution=0.6,flavor="igraph",n_iterations=2,directed=False)
print(A.obs.leiden.value_counts().to_string())
sc.tl.rank_genes_groups(A,"leiden",method="wilcoxon")
res={}
for cl in A.obs.leiden.cat.categories:
    d=sc.get.rank_genes_groups_df(A,group=cl).head(12)
    res[cl]=list(d["names"])
    print(f"\ncluster {cl} (n={(A.obs.leiden==cl).sum()}):", ", ".join(d['names']))
adA=A

# ── cell 13 · run_w9gk2a7ydavwdf7nqw69wgct3k · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np, scanpy as sc
ftg=pd.read_csv(".cache/fSalSal1_feature_table.txt.gz",sep="\t",low_memory=False)
ftg=ftg[ftg["# feature"]=="gene"].drop_duplicates("symbol")
nm=dict(zip(ftg.symbol.astype(str),ftg.name.astype(str)))
mk={}
for cl in adA.obs.leiden.cat.categories:
    d=sc.get.rank_genes_groups_df(adA,group=cl).head(10)
    mk[cl]=[(g, nm.get(g,"?")[:60]) for g in d["names"]]
    print(f"\n--- cluster {cl} (n={(adA.obs.leiden==cl).sum()})")
    for g,n in mk[cl]: print(f"    {g:18s} {n}")

# ── cell 14 · run_dfez41fbnpxb3dm4zrrc9k7xa6 · succeeded ────────────────────────────────────────────
import numpy as np, pandas as pd
amb_top=["zpld1a-2","LOC106607372","LOC106607375","LOC123723657","KEF54_p07","KEF54_p10","KEF54_p01","LOC100136352","KEF54_r01","KEF54_p11"]
hb=[g for g in adA.var_names if str(nm.get(g,"")).lower().find("globin")>=0 or "hemoglobin" in str(nm.get(g,"")).lower()]
print("genes de globina en la matriz:",len(hb))
C=adA.layers["counts"]
tot=np.asarray(C.sum(1)).ravel(); gen=np.asarray((C>0).sum(1)).ravel()
idx=[adA.var_names.get_loc(g) for g in hb]
hbf=np.asarray(C[:,idx].sum(1)).ravel()/tot
amb_in=[g for g in amb_top if g in adA.var_names]
ai=[adA.var_names.get_loc(g) for g in amb_in]
ambf=np.asarray(C[:,ai].sum(1)).ravel()/tot
df=pd.DataFrame(dict(cl=adA.obs.leiden.values,umi=tot,genes=gen,frac_globina=hbf,frac_ambiental=ambf))
t=df.groupby("cl",observed=True).agg(n=("umi","size"),umi_med=("umi","median"),genes_med=("genes","median"),
    globina=("frac_globina","median"),ambiental=("frac_ambiental","median")).sort_values("n",ascending=False)
t[["globina","ambiental"]]=(100*t[["globina","ambiental"]]).round(1)
print(t.to_string())

# ── cell 15 · run_gw56xrjvk53pzahtbev2jh4k9w · succeeded ────────────────────────────────────────────
import scanpy as sc, numpy as np, pandas as pd, os
sc.tl.umap(adA)
nombres={"0":"Neutrófilos","1":"Progenitor mieloide","2":"Eritrocitos","3":"Sin anotar (zpd+)",
 "4":"Estroma reticular","5":"Eritroide tfr1a+","6":"Linfocitos B","7":"Macrófagos/monocitos",
 "8":"Interrenal esteroidogénica","9":"Endotelio scavenger","10":"Linfocitos T","11":"Trombocitos",
 "12":"Células cromafines"}
adA.obs["tipo"]=adA.obs.leiden.map(nombres).astype("category")
print(adA.obs.tipo.value_counts().to_string())
adA.obs["n_genes_by_counts"]=np.asarray((adA.layers["counts"]>0).sum(1)).ravel()
adA.obs["total_counts"]=np.asarray(adA.layers["counts"].sum(1)).ravel()
vs=sc.get.rank_genes_groups_df(adA,None)
vs["group"]=vs["group"].map(nombres)
mkrs={nombres[c]:[g for g,_ in mk[c][:4]] for c in mk}
_map={}
exec(open(os.environ["CS_PLUGINS"]+"/claude-science/skills/cell-map/cell_map.py","rb").read(),_map)
print(_map["check_data"](adA))
print(_map["save_cell_map"](adA,"riñon_cefalico_02AB.cells.json",
    title="Riñón cefálico de Salmo salar — muestra 02 (mezcla A+B)",
    groups={"Tipo celular":"tipo","Cluster":"leiden"},
    vs_rest=vs, rest_test="Wilcoxon", markers=mkrs,
    genes=["lyz","mpx","cd74a","star","pnmt","stab2","cxcl12a","tfr1a","itga2b"]))

# ── cell 16 · run_r5kxa9swn1bwr2sap3mp3myymd · succeeded ────────────────────────────────────────────
import os, numpy as np, matplotlib.pyplot as plt
try:
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    print("figure helpers not loaded")
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}
apply_figure_style(frame="none", sizes=(9,8,7))
cols={'Neutrófilos':'#e0a04e','Progenitor mieloide':'#d67fab','Eritrocitos':'#6d4bb1','Sin anotar (zpd+)':'#6b8e3a',
 'Estroma reticular':'#3d6fd0','Eritroide tfr1a+':'#b0a6e6','Linfocitos B':'#7fbdd2','Macrófagos/monocitos':'#7a2c5e',
 'Interrenal esteroidogénica':'#75513c','Endotelio scavenger':'#2f9d96','Linfocitos T':'#d0534f','Trombocitos':'#c9b03a',
 'Células cromafines':'#6cc4a1'}
X=adA.obsm["X_umap"]; lab=adA.obs["tipo"].astype(str).values
n=adA.obs["tipo"].value_counts()
print("n por tipo:\n", n.to_string())
# Shows: Mapa UMAP de 3.895 células de riñón cefálico de Salmo salar (muestra 02, mezcla A+B): 13 poblaciones por agrupamiento de Leiden, cada una etiquetada sobre el mapa. La mayor es "Sin anotar (zpd+)" con 986 células y la menor cromafines con 14.
# Methods:
# 1. Matriz filtrada del proveedor de la muestra 02 (3.895 códigos de barras), contajes crudos.
# 2. Se excluyeron tRNA, rRNA, pseudogenes AGAT y zpld1a-2 (12.193 features) y los genes vistos en menos de 3 células.
# 3. Normalización a 10.000 UMI por célula, log1p, 2.000 genes variables, 30 componentes principales.
# 4. Vecinos k=15, agrupamiento de Leiden con resolución 0,6 y proyección UMAP.
# 5. Los nombres vienen de los marcadores de cada cluster (Wilcoxon contra el resto) leídos a mano sobre la anotación de fSalSal1.
fig,ax=plt.subplots(figsize=(7.2,5.0),layout="constrained")
for t,c in cols.items():
    m=lab==t
    ax.scatter(X[m,0],X[m,1],s=3,c=c,linewidths=0,rasterized=True)
for t,c in cols.items():
    m=lab==t; cx,cy=np.median(X[m,0]),np.median(X[m,1])
    ax.text(cx,cy,f"{t}\n(n={m.sum()})",ha="center",va="center",fontsize=7,color="black",
            bbox=dict(boxstyle="round,pad=0.15",fc="white",ec="none",alpha=0.75))
ax.set_xticks([]); ax.set_yticks([])
x0,x1=ax.get_xlim(); y0,y1=ax.get_ylim()
ax.annotate("",xy=(x0+0.13*(x1-x0),y0+0.02*(y1-y0)),xytext=(x0+0.02*(x1-x0),y0+0.02*(y1-y0)),arrowprops=dict(arrowstyle="->",lw=0.8,color="#6B6B6B"))
ax.annotate("",xy=(x0+0.02*(x1-x0),y0+0.15*(y1-y0)),xytext=(x0+0.02*(x1-x0),y0+0.02*(y1-y0)),arrowprops=dict(arrowstyle="->",lw=0.8,color="#6B6B6B"))
ax.text(x0+0.145*(x1-x0),y0+0.02*(y1-y0),"UMAP 1",fontsize=7,color="#6B6B6B",va="center")
ax.text(x0+0.02*(x1-x0),y0+0.17*(y1-y0),"UMAP 2",fontsize=7,color="#6B6B6B",ha="left")
ax.set_title("Riñón cefálico de Salmo salar, muestra 02 (mezcla A+B): 13 poblaciones celulares")
ax.margins(0.06)
fig.savefig("umap_02AB_tipos.png")
check_figure(fig,"umap_02AB_tipos.png",final_width_in=7.2,min_pt=7)
plt.close(fig)

# ── cell 17 · run_gkz1n1nwd4x5wgx7z7tx1hf10n · succeeded ────────────────────────────────────────────
import shutil, os, pandas as pd
d="/mnt/project-files/paso4/"
shutil.copy("umap_02AB_tipos.png", d+"umap_02AB_tipos.png")
shutil.copy("mapeo_receptores_fsalsal1.csv", d+"mapeo_receptores_fsalsal1.csv")
shutil.copy("riñon_cefalico_02AB.cells.json", d+"mapa_02AB.cells.json")
shutil.copy("riñon_cefalico_02AB.cells.json.still.png", d+"mapa_02AB.cells.json.still.png")
add = """

---

## 7. Anotación preliminar (muestra 02_AB, la más profunda)

Agrupamiento de Leiden sobre 3.895 células, excluyendo tRNA, rRNA, pseudogenes AGAT y `zpld1a-2`. Trece poblaciones, todas reconocibles como riñón cefálico de teleósteo:

| Población | Células | Marcadores que la definen |
|---|---|---|
| Sin anotar (zpd+) | 986 | LOC145864292, zpd, actina no muscular (LOC sin caracterizar) |
| Eritrocitos | 623 | hemoglobinas alfa-4 y beta |
| Neutrófilos | 475 | mpx, NADPH oxidasa 2, ncf2, mmp13, timp2 |
| Progenitor mieloide | 416 | plectina, ahnak, cd44b, receptor de CSF1 |
| Estroma reticular | 348 | cfd, c6.2, mbl2, cxcl12a, lyz |
| Linfocitos B | 241 | pax5, cadenas Ig kappa y lambda, cd79a |
| Eritroide tfr1a+ | 211 | hemoglobinas, receptor de transferrina 1a |
| Macrófagos/monocitos | 210 | lyz, c1qa, c1qb, cd74a, mpeg1.1, catepsina Z |
| Interrenal esteroidogénica | 136 | star, cyp11a1, cyp21, hsd3b1, fdx1b |
| Linfocitos T | 124 | constante de TCR alfa, integrina alfa-L |
| Endotelio scavenger | 74 | stab1, stab2, mrc1, endoglina, lectina hepática |
| Trombocitos | 37 | itga2b, integrina beta-3, f13a, receptor de trombopoyetina |
| Células cromafines | 14 | pnmt, transportador de noradrenalina, periferina |

![UMAP de la muestra 02](umap_02AB_tipos.png)

Las trece poblaciones de la muestra 02, con el número de células de cada una.

Aparecen los dos componentes propios del riñón cefálico (interrenal esteroidogénico y cromafín) además del tejido hematopoyético, así que el muestreo del órgano fue correcto. Los eritrocitos son la fuente más probable del ARN ambiental: las hemoglobinas encabezan el perfil del fondo.

El cluster mayor, 986 células, no se puede anotar: sus marcadores son genes `LOC1458…` sin caracterizar de la anotación nueva de fSalSal1, más `zpd`. No es ruido (tiene la mediana más alta de UMI y genes, 2.677 y 2.238, y la fracción ambiental más baja). Queda por identificar.

## 8. Mapeo de receptores

`mapeo_receptores_fsalsal1.csv` relaciona los 216 receptores curados con su feature en la matriz. **161 tienen equivalencia, 29 de los 32 tier-0.** Los 55 restantes son parálogos de MHC I/II, TLR18–22 y receptores de quimioquina cuyas entradas de UniProt no traen símbolo de gen; se recuperan alineando sus secuencias contra el proteoma de fSalSal1.
"""
open("REPORT.md","a").write(add)
shutil.copy("REPORT.md", d+"inventario_qc_singlecell.md")
print(sorted(os.listdir(d)))

# ── cell 18 · run_y1098y9w00js8k8rhq5f9v62wy · succeeded ────────────────────────────────────────────
p="REPORT.md"; t=open(p).read()
old=t[t.index("## 6. Etiquetas de las muestras"):t.index("\n\n\n---")]
new="""## 6. Etiquetas de las muestras

Confirmado por Cristian: **el genogrupo que falló fue el A, no el B**. Las carpetas se leen tal cual: `01_Ctrl` = control, `02_AB` = mezcla de genogrupos A+B, `03_B` = genogrupo B. No hay condición de genogrupo A solo, así que las comparaciones posibles son control vs. B y control vs. A+B."""
open(p,"w").write(t.replace(old,new))
import shutil; shutil.copy(p,"/mnt/project-files/paso4/inventario_qc_singlecell.md")
print(open(p).read()[t.index("## 6."):t.index("## 6.")+420])

# ── cell 19 · run_5f6n4h4gx52p2z5krgd5f068fd · succeeded ────────────────────────────────────────────
import shutil; shutil.copy("codigo_qc_singlecell.py","/mnt/project-files/paso4/codigo_qc_singlecell.py"); print("ok")

# ── added by Claude Science, not run in the chat ──
# These cells ran in separate Python sessions. Each __variables__ call simulates a session switch by saving, clearing or restoring variables (keep and back are cell numbers).
# If you re-run this file, the working directory, global random seeds, open figures and library settings will still carry over between cells.
def __variables__(keep, names, back, saved={}):
    now = __import__("sys")._getframe(1).f_locals
    if keep:
        saved[keep] = {**now}
    for n in names.split():
        now.pop(n, None)
    now.update({**saved.pop(back, {}), **now})

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="A M R X _ add apply_figure_style ax base bcf bcs c check_figure cl cols d dst f fid fig ftg g gen goodness_arrow hb i ids j k lo m mp n names nm nombres o out p panel_crops panel_letter r raw rec render_check res rows s sel set_frame sym t top tot u umi vs y", back=0)

# ── cell 20 · run_xz7vrynv9zdg9814f7xba9cnjk · failed — kept as far as the statement that failed in the chat, since later cells may use what it set before that; a re-run prints its error and goes on ──
try:
    import gzip,os,re,numpy as np,pandas as pd,scipy.io as sio,scipy.sparse as sp,anndata as ad
    base="/mnt/user-data/uploads/Soluscell_data"
    filt={"01_Ctrl":"INCA2001_01_Ctrl/counts_matrix/matrix_filtered",
          "02_AB":"INCA2001_02_AB/counts_matrix/filtered_matrix",
          "03_B":"INCA2001_03_B/counts_matrix/filtered_matrix"}
    rawp={"01_Ctrl":"INCA2001_01_Ctrl/counts_matrix/raw_matrix",
          "02_AB":"INCA2001_02_AB/counts_matrix/raw_matrix",
          "03_B":"INCA2001_03_B/counts_matrix/raw_matrix"}
    def load(d):
        bcf=[f for f in os.listdir(d) if f.startswith("barcodes")][0]
        with gzip.open(os.path.join(d,bcf),"rt") as f: bcs=np.array([l.strip() for l in f])
        with gzip.open(os.path.join(d,"features.tsv.gz"),"rt") as f: ids=np.array([l.split("\t")[0] for l in f]) if os.path.exists(os.path.join(d,"features.tsv.gz")) else None
        with gzip.open(os.path.join(d,"matrix.mtx.gz"),"rb") as f: M=sp.csc_matrix(sio.mmread(f))
        return M,bcs,ids
    with gzip.open(os.path.join(base,filt["01_Ctrl"],"features.tsv.gz"),"rt") as f:
        fid=np.array([l.split("\t")[0] for l in f])
    sym=np.array([i[5:] if i.startswith("gene-") else i for i in fid])
    keep=~np.array([bool(re.match(r'(trna|KEF54_[rp])',s)) for s in sym])
    print("features conservados:",keep.sum(),"de",len(sym))
    SOUP={}; CELL={}
    for s in filt:
        Mf,bcf_,_=load(os.path.join(base,filt[s]))
        Mr,bcr,_=load(os.path.join(base,rawp[s]))
        u=np.asarray(Mr.sum(0)).ravel()
        empty=(u>=10)&(u<100)
        soup=np.asarray(Mr[:,empty].sum(1)).ravel().astype(float); soup/=soup.sum()
        SOUP[s]=soup[keep]; CELL[s]=(Mf[keep,:],bcf_)
        print(f"{s}: celulas {Mf.shape[1]}, gotas vacias usadas {empty.sum():,}")
        del Mr
except Exception:
    __import__("builtins").print("cell 20 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ── cell 21 · run_7q9b8cwge9kv2by2x3705y2b26 · succeeded ────────────────────────────────────────────
import gzip,os,re,numpy as np,pandas as pd,scipy.io as sio,scipy.sparse as sp
os.makedirs(".cache",exist_ok=True)
base="/mnt/user-data/uploads/Soluscell_data"
filt={"01_Ctrl":"INCA2001_01_Ctrl/counts_matrix/matrix_filtered",
      "02_AB":"INCA2001_02_AB/counts_matrix/filtered_matrix",
      "03_B":"INCA2001_03_B/counts_matrix/filtered_matrix"}
rawp={"01_Ctrl":"INCA2001_01_Ctrl/counts_matrix/raw_matrix",
      "02_AB":"INCA2001_02_AB/counts_matrix/raw_matrix",
      "03_B":"INCA2001_03_B/counts_matrix/raw_matrix"}
def load(d):
    bcf=[f for f in os.listdir(d) if f.startswith("barcodes")][0]
    with gzip.open(os.path.join(d,bcf),"rt") as f: bcs=np.array([l.strip() for l in f])
    with gzip.open(os.path.join(d,"matrix.mtx.gz"),"rb") as f: M=sp.csc_matrix(sio.mmread(f))
    return M,bcs
with gzip.open(os.path.join(base,filt["01_Ctrl"],"features.tsv.gz"),"rt") as f:
    fid=np.array([l.split("\t")[0] for l in f])
sym=np.array([i[5:] if i.startswith("gene-") else i for i in fid])
keep=~np.array([bool(re.match(r'(trna|KEF54_[rp])',s)) for s in sym])
symk=sym[keep]; print("features conservados:",keep.sum())
SOUP={}; CELL={}
for s in filt:
    Mf,bcf_=load(os.path.join(base,filt[s]))
    Mr,_=load(os.path.join(base,rawp[s]))
    u=np.asarray(Mr.sum(0)).ravel(); empty=(u>=10)&(u<100)
    soup=np.asarray(Mr[:,empty].sum(1)).ravel().astype(float); soup/=soup.sum()
    SOUP[s]=soup[keep]; CELL[s]=(sp.csr_matrix(Mf[keep,:].T),bcf_)
    print(f"{s}: celulas {Mf.shape[1]}, gotas vacias {empty.sum():,}, top sopa {symk[np.argsort(-SOUP[s])[:3]]}")
    del Mr,Mf
print("listo")

# ── cell 22 · run_87jr6tn7dakv5g0yj7fewqf6yj · succeeded ────────────────────────────────────────────
import scanpy as sc, anndata as ad, numpy as np, scipy.sparse as sp
sc.settings.verbosity=1
A=ad.concat({s:ad.AnnData(CELL[s][0].astype(np.float32)) for s in CELL},label="muestra",index_unique="-")
A.var_names=symk; A.var_names_make_unique()
sc.pp.filter_cells(A,min_genes=300)
print("celulas tras >=300 genes:",A.shape, A.obs.muestra.value_counts().to_dict())
A.layers["raw"]=A.X.copy()
B=A.copy()
sc.pp.normalize_total(B,target_sum=1e4); sc.pp.log1p(B)
sc.pp.highly_variable_genes(B,n_top_genes=2000,batch_key="muestra")
sc.pp.pca(B,n_comps=30,mask_var="highly_variable")
sc.pp.neighbors(B,n_neighbors=15)
sc.tl.leiden(B,resolution=1.0,key_added="cl0",flavor="igraph",n_iterations=2,directed=False)
A.obs["cl0"]=B.obs["cl0"].values
print("clusters previos:",A.obs.cl0.nunique())
print(A.obs.groupby(["muestra","cl0"],observed=True).size().unstack(fill_value=0).to_string())
del B

# ── cell 23 · run_zqxnew4f5hyz8pbd5fdt1dbk12 · succeeded ────────────────────────────────────────────
import numpy as np, scipy.sparse as sp, pandas as pd
X=A.layers["raw"].tocsr().astype(np.float32)
tot=np.asarray(X.sum(1)).ravel()
mus=A.obs["muestra"].values.astype(str); cls=A.obs["cl0"].values.astype(str)
rho=np.zeros(X.shape[0],dtype=np.float32)
tab=[]
for s in ["01_Ctrl","02_AB","03_B"]:
    soup=SOUP[s].astype(np.float64)
    top=np.argsort(-soup)[:200]
    for c in np.unique(cls):
        m=(mus==s)&(cls==c)
        if m.sum()<10: continue
        obs=np.asarray(X[m][:,top].sum(0)).ravel()/tot[m].sum()
        r=np.clip(np.percentile(obs/soup[top],25),0,0.6)
        rho[m]=r; tab.append(dict(muestra=s,cluster=c,n=int(m.sum()),rho=round(float(r),3)))
T=pd.DataFrame(tab).pivot(index="cluster",columns="muestra",values="rho")
print("rho estimado (fracción de UMI atribuida a sopa):"); print(T.to_string())
print("\nrho mediano por muestra:", {s:round(float(np.median(rho[mus==s])),3) for s in ["01_Ctrl","02_AB","03_B"]})
# resta
d=np.diff(X.indptr)
for s in ["01_Ctrl","02_AB","03_B"]:
    soup=SOUP[s].astype(np.float32)
    rows=np.where(mus==s)[0]
    sel=np.zeros(X.shape[0],bool); sel[rows]=True
    rowfac=np.repeat(np.where(sel,rho*tot,0).astype(np.float32),d)
    X.data-=rowfac*soup[X.indices]
X.data=np.maximum(np.floor(X.data),0).astype(np.float32)
X.eliminate_zeros()
tot2=np.asarray(X.sum(1)).ravel()
print("\nUMI retenidos tras la resta: %.1f%% del total"%(100*tot2.sum()/tot.sum()))
A.layers["corr"]=X
A.obs["rho"]=rho; A.obs["umi_corr"]=tot2; A.obs["umi_raw"]=tot
ok=tot2>=200
print("celulas con >=200 UMI corregidos:",int(ok.sum()),"de",len(ok))
A=A[ok].copy()
print(A.shape, A.obs.muestra.value_counts().to_dict())

# ── cell 24 · run_fn6ngzwtwtbfnft3qysetq5ypm · succeeded ────────────────────────────────────────────
import scanpy as sc, anndata as ad, numpy as np, scipy.sparse as sp
A=ad.concat({s:ad.AnnData(CELL[s][0].astype(np.float32)) for s in CELL},label="muestra",index_unique="-")
A.var_names=symk; A.var_names_make_unique()
sc.pp.filter_cells(A,min_genes=300)
A.layers["raw"]=A.X.copy()
B=A.copy(); sc.pp.normalize_total(B,target_sum=1e4); sc.pp.log1p(B)
sc.pp.highly_variable_genes(B,n_top_genes=2000,batch_key="muestra")
sc.pp.pca(B,n_comps=30,mask_var="highly_variable"); sc.pp.neighbors(B,n_neighbors=15)
sc.tl.leiden(B,resolution=1.0,key_added="cl0",flavor="igraph",n_iterations=2,directed=False)
A.obs["cl0"]=B.obs["cl0"].values
A.write(".cache/A_raw_cl0.h5ad")
print(A.shape, A.obs.cl0.nunique(), "guardado")
del B

# ── cell 25 · run_ahydqdz8fgfb31dbcandq6gtyw · succeeded ────────────────────────────────────────────
import numpy as np, pandas as pd, scipy.sparse as sp
X=A.layers["raw"].tocsr().astype(np.float32)
tot=np.asarray(X.sum(1)).ravel()
mus=A.obs["muestra"].values.astype(str); cls=A.obs["cl0"].values.astype(str)
clu=np.unique(cls)
# fraccion de expresion por cluster
F=np.vstack([np.asarray(X[cls==c].sum(0)).ravel()/tot[cls==c].sum() for c in clu])  # clusters x genes
spec={}
for i,c in enumerate(clu):
    otros=np.delete(F,i,axis=0).max(axis=0)
    # genes especificos del cluster c: alta fraccion aqui, >=20x que en cualquier otro
    cand=np.where((F[i]>1e-4)&(F[i]>=20*np.maximum(otros,1e-9)))[0]
    spec[c]=cand
print("genes especificos por cluster:",{c:len(v) for c,v in spec.items()})
rho=np.zeros(X.shape[0],dtype=np.float32); tab=[]
for s in ["01_Ctrl","02_AB","03_B"]:
    soup=SOUP[s].astype(np.float64)
    for i,c in enumerate(clu):
        m=(mus==s)&(cls==c)
        if m.sum()<10: continue
        # usar genes especificos de OTROS clusters que esten presentes en la sopa
        g=np.concatenate([spec[d] for d in clu if d!=c]) if len(clu)>1 else np.array([],int)
        g=np.unique(g); g=g[soup[g]>1e-6]
        if len(g)<10: tab.append(dict(muestra=s,cluster=c,n=int(m.sum()),rho=np.nan,ngenes=len(g))); continue
        obs=np.asarray(X[m][:,g].sum(0)).ravel()/tot[m].sum()
        r=float(np.clip(np.median(obs/soup[g]),0,0.6))
        rho[m]=r; tab.append(dict(muestra=s,cluster=c,n=int(m.sum()),rho=round(r,3),ngenes=len(g)))
T=pd.DataFrame(tab)
print("\nrho por cluster y muestra:"); print(T.pivot(index="cluster",columns="muestra",values="rho").to_string())
print("\nrho mediano global: %.3f"%np.median(rho[rho>0]))

# ── cell 26 · run_k59x5wa1q4c51hxc3mqjqbym9z · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
ftg=pd.read_csv(".cache/fSalSal1_feature_table.txt.gz",sep="\t",low_memory=False)
ftg=ftg[ftg["# feature"]=="gene"].drop_duplicates("symbol")
nm=dict(zip(ftg.symbol.astype(str),ftg.name.astype(str)))
hb=[g for g in A.var_names if "globin" in str(nm.get(g,"")).lower()]
hbi=np.array([A.var_names.get_loc(g) for g in hb])
print("genes de globina:",len(hb))
hbs={s:float(SOUP[s][hbi].sum()) for s in SOUP}
print("fracción de globina en la sopa:",{k:round(v,3) for k,v in hbs.items()})
rows=[]
for c in clu:
    for s in ["01_Ctrl","02_AB","03_B"]:
        m=(mus==s)&(cls==c)
        if m.sum()<10: continue
        f=float(np.asarray(X[m][:,hbi].sum()).sum()/tot[m].sum())
        rows.append(dict(cluster=c,muestra=s,n=int(m.sum()),hb=round(f,3),rho=round(min(f/hbs[s],1),3)))
H=pd.DataFrame(rows)
print("\nfracción de globina por cluster (hb) y rho implícito:")
print(H.pivot(index="cluster",columns="muestra",values="hb").to_string())
print(H.pivot(index="cluster",columns="muestra",values="rho").to_string())

# ── cell 27 · run_98zyvjppcgf5t6sgpsv508r7s6 · succeeded ────────────────────────────────────────────
import numpy as np, scipy.sparse as sp
rho_s={}
for s in ["01_Ctrl","02_AB","03_B"]:
    v=H[H.muestra==s].rho.min()
    rho_s[s]=float(v)
print("rho conservador por muestra (mínimo entre clusters):",{k:round(v,3) for k,v in rho_s.items()})
Xc=A.layers["raw"].tocsr().astype(np.float32).copy()
tot=np.asarray(Xc.sum(1)).ravel()
d=np.diff(Xc.indptr)
rho=np.array([rho_s[s] for s in mus],dtype=np.float32)
for s in ["01_Ctrl","02_AB","03_B"]:
    soup=SOUP[s].astype(np.float32)
    fac=np.where(mus==s,rho*tot,0).astype(np.float32)
    Xc.data-=np.repeat(fac,d)*soup[Xc.indices]
Xc.data=np.maximum(np.floor(Xc.data),0).astype(np.float32); Xc.eliminate_zeros()
tc=np.asarray(Xc.sum(1)).ravel(); gc=np.asarray((Xc>0).sum(1)).ravel()
print("UMI retenidos: %.1f%%"%(100*tc.sum()/tot.sum()))
import pandas as pd
print(pd.DataFrame({"muestra":mus,"umi":tc,"genes":gc}).groupby("muestra").median().round(0).to_string())
A.layers["corr"]=Xc; A.obs["umi_corr"]=tc; A.obs["genes_corr"]=gc; A.obs["umi_raw"]=tot; A.obs["rho"]=rho
ok=(tc>=250)&(gc>=200)
print("\nceluas que pasan (>=250 UMI y >=200 genes corregidos):",int(ok.sum()))
Ac=A[ok].copy(); Ac.X=Ac.layers["corr"].copy()
print(Ac.obs.muestra.value_counts().to_dict())
Ac.write(".cache/Ac_corr.h5ad"); print("guardado")

# ── cell 28 · run_m9bc5gg5j36sfcx6g8v6t1fpcp · succeeded ────────────────────────────────────────────
import numpy as np, scipy.sparse as sp, pandas as pd
Xc=A.layers["raw"].tocsr().astype(np.float32).copy()
tot=np.asarray(Xc.sum(1)).ravel(); d=np.diff(Xc.indptr)
for s in ["01_Ctrl","02_AB","03_B"]:
    soup=SOUP[s].astype(np.float32)
    fac=np.where(mus==s,rho_s[s]*tot,0).astype(np.float32)
    Xc.data-=np.repeat(fac,d)*soup[Xc.indices]
Xc.data=np.maximum(Xc.data,0).astype(np.float32); Xc.eliminate_zeros()
tc=np.asarray(Xc.sum(1)).ravel(); gc=np.asarray((Xc>0).sum(1)).ravel()
print("UMI retenidos: %.1f%%"%(100*tc.sum()/tot.sum()))
print(pd.DataFrame({"muestra":mus,"umi":tc,"genes":gc}).groupby("muestra").median().round(0).to_string())
A.layers["corr"]=Xc; A.obs["umi_corr"]=tc; A.obs["genes_corr"]=gc
ok=(tc>=250)&(gc>=200)
print("celulas que pasan:",int(ok.sum()))
Ac=A[ok].copy(); Ac.X=Ac.layers["corr"].copy()
print(Ac.obs.muestra.value_counts().to_dict())
hbi2=np.array([Ac.var_names.get_loc(g) for g in hb])
f_antes=np.asarray(Ac.layers["raw"][:,hbi2].sum())/Ac.obs.umi_raw.sum()
f_desp=np.asarray(Ac.layers["corr"][:,hbi2].sum())/Ac.obs.umi_corr.sum()
print("fracción de globina: antes %.3f, después %.3f"%(f_antes,f_desp))
z=Ac.var_names.get_loc("zpld1a-2")
print("fracción de zpld1a-2: antes %.4f, después %.4f"%(Ac.layers["raw"][:,z].sum()/Ac.obs.umi_raw.sum(), Ac.layers["corr"][:,z].sum()/Ac.obs.umi_corr.sum()))
Ac.write(".cache/Ac_corr.h5ad"); print("guardado")

# ── cell 29 · run_crnxmhahhttrrmw61jq22echah · succeeded ────────────────────────────────────────────
import scanpy as sc, numpy as np, pandas as pd
zc=np.asarray(Ac.layers["corr"][:,Ac.var_names.get_loc("zpld1a-2")].todense()).ravel()
print("zpld1a-2: fracción de células con señal tras corregir: %.2f"%( (zc>0).mean()))
print(pd.DataFrame({"cl":Ac.obs.cl0.values,"z":zc/np.maximum(Ac.obs.umi_corr.values,1)}).groupby("cl").z.median().round(4).to_string())
sc.pp.normalize_total(Ac,target_sum=1e4); sc.pp.log1p(Ac)
Ac.raw=Ac
sc.pp.highly_variable_genes(Ac,n_top_genes=2500,batch_key="muestra")
sc.pp.pca(Ac,n_comps=40,mask_var="highly_variable")
import scanpy.external as sce
sce.pp.harmony_integrate(Ac,"muestra",max_iter_harmony=20)
sc.pp.neighbors(Ac,n_neighbors=15,use_rep="X_pca_harmony")
sc.tl.leiden(Ac,resolution=0.8,key_added="cl",flavor="igraph",n_iterations=2,directed=False)
sc.tl.umap(Ac)
print("\nclusters:",Ac.obs.cl.nunique())
print(Ac.obs.groupby(["cl","muestra"],observed=True).size().unstack(fill_value=0).to_string())
Ac.write(".cache/Ac_integrado.h5ad"); print("guardado")

# ── cell 30 · run_bqp9qhsb12rtbc6awxp8grnhn7 · succeeded ────────────────────────────────────────────
import scanpy as sc, pandas as pd
sc.tl.rank_genes_groups(Ac,"cl",method="wilcoxon")
mk2={}
for c in Ac.obs.cl.cat.categories:
    d=sc.get.rank_genes_groups_df(Ac,group=c).head(10)
    mk2[c]=list(d["names"])
    print(f"\n--- cl {c} (n={(Ac.obs.cl==c).sum()})")
    for g in d["names"]: print(f"    {g:18s} {str(nm.get(g,'?'))[:58]}")

# ── cell 31 · run_3475ebw4kg40p7k2pzqefwshm4 · failed — kept as far as the statement that failed in the chat, since later cells may use what it set before that; a re-run prints its error and goes on ──
try:
    import numpy as np, pandas as pd, scipy.sparse as sp
    nombres={"0":"Eritrocitos","1":"Mieloide/granulocito (superficial)","2":"Mieloide/granulocito 2 (superficial)",
     "3":"Población zpld1a/zpd+","4":"Progenitor cd44b+","5":"Macrófagos/monocitos","6":"Linfocitos B",
     "7":"Estroma/fibroblasto","8":"Interrenal esteroidogénica","9":"Músculo esquelético","10":"Endotelio scavenger"}
    Ac.obs["tipo"]=Ac.obs.cl.map(nombres).astype("category")
    cond={"01_Ctrl":"Control","02_AB":"A+B","03_B":"Genogrupo B"}
    Ac.obs["condicion"]=Ac.obs.muestra.map(cond).astype("category")
    print(pd.crosstab(Ac.obs.tipo,Ac.obs.condicion).to_string())

    mp=pd.read_csv("/mnt/project-files/paso4/mapeo_receptores_fsalsal1.csv")
    mp=mp[mp.feature_matriz.notna()&(mp.feature_matriz!="")]
    mp["sym"]=mp.feature_matriz.str.replace("gene-","",regex=False)
    rec=[g for g in mp.sym.unique() if g in Ac.var_names]
    print("\nreceptores presentes en la matriz:",len(rec))
    ri=[Ac.var_names.get_loc(g) for g in rec]
    Xl=Ac.X[:,ri]            # log-normalizado
    det=(Ac.layers["corr"][:,ri]>0)
    out=[]
    tipos=list(Ac.obs.tipo.cat.categories)
    for j,g in enumerate(rec):
        row={"gen":g}
        row["pct_celulas"]=round(100*float(det[:,j].mean()),1)
        for t in tipos:
            m=(Ac.obs.tipo==t).values
            row["pct_"+t]=round(100*float(det[m,j].mean()),1)
        for c in ["Control","A+B","Genogrupo B"]:
            m=(Ac.obs.condicion==c).values
            row["media_"+c]=round(float(Xl[m,j].mean()),3)
        out.append(row)
    R=pd.DataFrame(out).merge(mp[["sym","Entry","gen_x" if "gen_x" in mp else "gen","proteina","familia","tier0"]].rename(columns={"sym":"gen"}),on="gen",how="left")
except Exception:
    __import__("builtins").print("cell 31 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ── cell 32 · run_s4m79hnqkvyxkw9gd5yevmmbyv · succeeded ────────────────────────────────────────────
meta=mp[["sym","Entry","proteina","familia","tier0"]].drop_duplicates("sym").rename(columns={"sym":"gen"})
R=pd.DataFrame(out).merge(meta,on="gen",how="left").sort_values("pct_celulas",ascending=False)
R.to_csv("receptores_expresion.csv",index=False)
print("receptores evaluados:",len(R))
print("detectados en >=5%% de celulas: %d | >=1%%: %d | 0%%: %d"%((R.pct_celulas>=5).sum(),(R.pct_celulas>=1).sum(),(R.pct_celulas==0).sum()))
cols=["gen","proteina","familia","pct_celulas","pct_Macrófagos/monocitos","pct_Linfocitos B","pct_Endotelio scavenger","pct_Estroma/fibroblasto"]
print("\n--- tier-0 (%d presentes) ---"%int(R.tier0.sum()))
print(R[R.tier0==True][cols].to_string(index=False))
print("\n--- los 20 más detectados del panel completo ---")
print(R[cols].head(20).to_string(index=False))

# ── cell 33 · run_1t46nt649m5p1rc93t4s74d0m9 · succeeded ────────────────────────────────────────────
import os, scanpy as sc, numpy as np
Ac.obs["n_genes_by_counts"]=Ac.obs["genes_corr"].values
Ac.obs["total_counts"]=Ac.obs["umi_corr"].values
vs=sc.get.rank_genes_groups_df(Ac,None); vs["group"]=vs["group"].map(nombres)
mks={nombres[c]:mk2[c][:4] for c in mk2}
_m={}
exec(open(os.environ["CS_PLUGINS"]+"/claude-science/skills/cell-map/cell_map.py","rb").read(),_m)
print(_m["check_data"](Ac))
res=_m["save_cell_map"](Ac,"riñon_cefalico_integrado.cells.json",
  title="Riñón cefálico de Salmo salar — tres condiciones, fondo ambiental corregido",
  groups={"Tipo celular":"tipo","Cluster":"cl"}, sample={"Muestra":"muestra"},
  compare=("Condición","condicion",{"Genogrupo B":"Infectadas con genogrupo B","Control":"Control"}),
  vs_rest=vs, rest_test="Wilcoxon", markers=mks,
  genes=["cd74a","c1qa","stab2","tfr1a","tlr1","cxcr4","star","lyz"])
print(res)

# ── cell 34 · run_1p9k2yztgjc8bs1qrhxkyqqd83 · succeeded ────────────────────────────────────────────
import os, numpy as np, pandas as pd, matplotlib.pyplot as plt
try:
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    print("figure helpers not loaded"); apply_figure_style=set_frame=panel_letter=goodness_arrow=check_figure=render_check=panel_crops=lambda *a,**k:{}
apply_figure_style(frame="boxed",sizes=(9,8,7))
tipos=[t for t in Ac.obs.tipo.cat.categories if t!="Músculo esquelético"]
sel=R[R.pct_celulas>=4].copy().head(18)
M=np.array([[sel.iloc[i]["pct_"+t]/max(sel.iloc[i]["pct_celulas"],1e-9) for t in tipos] for i in range(len(sel))])
L=np.log2(np.clip(M,0.125,8))
etq=[f"{g} — {p[:34]}" for g,p in zip(sel.gen,sel.proteina)]
print("receptores en la figura:",len(sel),"| rango log2:",round(L.min(),2),round(L.max(),2))
# Shows: Mapa de calor del enriquecimiento de 18 receptores del salmón por tipo celular en riñón cefálico: log2 del porcentaje de células que lo detectan en cada tipo frente al porcentaje global. Stabilin-1 y -2 se enriquecen 1,3 veces en log2 en endotelio scavenger y C1q 0,9 en macrófagos; el resto se queda cerca de cero.
# Methods:
# 1. 49.779 células de las tres muestras, contajes con el fondo ambiental restado (rho 0,43–0,50 estimado con hemoglobinas como testigo).
# 2. Integración con harmony por muestra y agrupamiento de Leiden; los nombres salen de los marcadores de cada cluster.
# 3. Para cada receptor se calcula el porcentaje de células con al menos un UMI en cada tipo y en el total.
# 4. El color es el log2 del cociente entre ambos; se recorta a ±3 y se excluye el cluster de músculo esquelético.
# 5. Se muestran los 18 receptores detectados en al menos un 4 % de las células.
fig,ax=plt.subplots(figsize=(7.2,5.6),layout="constrained")
im=ax.imshow(L,cmap="RdBu_r",vmin=-1.5,vmax=1.5,aspect="auto")
ax.set_xticks(range(len(tipos)),tipos,rotation=35,ha="right")
ax.set_yticks(range(len(sel)),etq)
for i in range(L.shape[0]):
    for j in range(L.shape[1]):
        ax.text(j,i,f"{L[i,j]:.1f}",ha="center",va="center",fontsize=6,
                color="white" if abs(L[i,j])>1.0 else "black")
cb=fig.colorbar(im,ax=ax,shrink=0.6); cb.set_label("log2 (detección en el tipo / detección global)",fontsize=7)
ax.set_title("Enriquecimiento de los receptores candidatos por tipo celular")
fig.savefig("receptores_por_tipo.png")
check_figure(fig,"receptores_por_tipo.png",final_width_in=7.2,min_pt=6)
plt.close(fig)

# ── cell 35 · run_70h76rnd7vpfd4nc8jhd6849s4 · succeeded ────────────────────────────────────────────
import os, numpy as np, matplotlib.pyplot as plt
try:
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    apply_figure_style=check_figure=lambda *a,**k:{}
apply_figure_style(frame="boxed",sizes=(9,8,7))
# Shows: Mapa de calor del enriquecimiento de 18 receptores del salmón por tipo celular en riñón cefálico: log2 del porcentaje de células que lo detectan en cada tipo frente al porcentaje global. Los valores van de -0,8 a 2,4: el receptor de IL-13 alfa-2 marca 2,4 en estroma, stabilin-2 1,6 y stabilin-1 1,3 en endotelio scavenger, integrina alfa-X 1,2 y C1q 0,9 en macrófagos.
# Changed: la línea anterior decía que fuera de stabilin y C1q todo quedaba cerca de cero; hay más valores altos, ahora enumerados.
# Methods:
# 1. 49.779 células de las tres muestras, contajes con el fondo ambiental restado (rho 0,43–0,50 estimado con hemoglobinas como testigo).
# 2. Integración con harmony por muestra y agrupamiento de Leiden; los nombres salen de los marcadores de cada cluster.
# 3. Para cada receptor se calcula el porcentaje de células con al menos un UMI en cada tipo y en el total.
# 4. El color es el log2 del cociente entre ambos; se recorta a ±1,5 y se excluye el cluster de músculo esquelético.
# 5. Se muestran los 18 receptores detectados en al menos un 4 % de las células.
fig,ax=plt.subplots(figsize=(7.2,5.6),layout="constrained")
im=ax.imshow(L,cmap="RdBu_r",vmin=-1.5,vmax=1.5,aspect="auto")
ax.set_xticks(range(len(tipos)),tipos,rotation=35,ha="right")
ax.set_yticks(range(len(sel)),etq)
for i in range(L.shape[0]):
    for j in range(L.shape[1]):
        ax.text(j,i,f"{L[i,j]:.1f}",ha="center",va="center",fontsize=6,color="white" if abs(L[i,j])>1.0 else "black")
cb=fig.colorbar(im,ax=ax,shrink=0.6); cb.set_label("log2 (detección en el tipo / detección global)",fontsize=7)
ax.set_title("Enriquecimiento de los receptores candidatos por tipo celular")
fig.savefig("receptores_por_tipo.png")
check_figure(fig,"receptores_por_tipo.png",final_width_in=7.2,min_pt=6)
plt.close(fig)
print("ok")

# ── cell 36 · run_0n7jybg1cmmhf7t2y65xxm4fn6 · succeeded ────────────────────────────────────────────
import shutil, pandas as pd, numpy as np
d="/mnt/project-files/paso4/"
R.to_csv("receptores_expresion.csv",index=False)
top=R[R.pct_celulas>=5][["gen","proteina","familia","pct_celulas","tier0"]]
filas="\n".join(f"| {r.gen} | {r.proteina[:52]} | {r.familia} | {r.pct_celulas} | {'sí' if r.tier0 else 'no'} |" for r in top.itertuples())
add=f"""

---

## 9. Corrección del fondo e integración de las tres muestras

Estimé la contaminación con las hemoglobinas como gen testigo: en el cluster más limpio de cada muestra toda la señal de globina tiene que venir del fondo, y de ahí sale la fracción contaminante. Resultado: **rho = 0,46 (control), 0,43 (A+B) y 0,50 (genogrupo B)**. Es decir, cerca de la mitad de los UMI de una célula típica son ARN libre. Resté ese perfil célula a célula sin truncar a enteros; la globina baja del 8,1 % al 6,0 % de los UMI y `zpld1a-2` del 10,1 % al 6,7 %.

Un aviso sobre `zpld1a-2`: después de corregir sigue presente en el **100 % de las células** y con la misma proporción en todos los clusters (6–8 %). Eso no es expresión, es un artefacto del modelo génico o contaminación sistemática. Conviene excluirlo del análisis por completo.

Integré las 49.779 células con harmony por muestra. Las tres condiciones aportan células a los once clusters, así que la corrección de lote funcionó.

| Tipo celular | Control | A+B | Genogrupo B |
|---|---|---|---|
| Eritrocitos | 4.055 | 273 | 4.044 |
| Mieloide/granulocito (superficial) | 7.025 | 811 | 5.565 |
| Mieloide/granulocito 2 (superficial) | 4.620 | 436 | 4.934 |
| Progenitor cd44b+ | 2.953 | 1.115 | 3.899 |
| Macrófagos/monocitos | 843 | 431 | 1.376 |
| Endotelio scavenger | 785 | 81 | 775 |
| Interrenal esteroidogénica | 881 | 142 | 667 |
| Población zpld1a/zpd+ | 446 | 273 | 674 |
| Linfocitos B | 370 | 208 | 620 |
| Estroma/fibroblasto | 568 | 115 | 576 |
| Músculo esquelético | 114 | 10 | 94 |

La resolución del conjunto integrado es **menor** que la de la muestra 02 sola: los linfocitos T, los trombocitos y las células cromafines no se separan, porque las 45.000 células de las muestras 01 y 03 son demasiado superficiales y arrastran el agrupamiento. Para preguntas de tipo celular fino, la muestra 02 sigue siendo la mejor base.

## 10. Expresión del panel de receptores

`receptores_expresion.csv` tiene los 151 receptores evaluables, con el porcentaje de células que los detectan en total y por tipo celular, y la media de expresión por condición.

- **23 receptores se detectan en ≥5 % de las células**, 61 en ≥1 % y **32 no se detectan en ninguna célula**.
- De los 32 tier-0, 28 llegaron a la matriz; sólo 9 se detectan en ≥1 % de las células.

| Gen | Proteína | Familia | % células | tier-0 |
|---|---|---|---|---|
{filas}

![Enriquecimiento por tipo celular](receptores_por_tipo.png)

Enriquecimiento de los 18 receptores más detectados por tipo celular, como log2 del cociente entre la detección en el tipo y la detección global.

Lo que se sostiene: **stabilin-1 y stabilin-2 en el endotelio scavenger** (1,3 y 1,6 en log2), **C1q e integrina alfa-X en macrófagos** (0,9 y 1,2), el receptor de IL-13 alfa-2 y el componente C6 en el estroma, y el receptor de transferrina 1a en eritrocitos. `cd74a` y MARCO se detectan en muchas células pero sin enriquecimiento en ningún tipo, lo que en estos datos es la firma del fondo residual más que de expresión ubicua.

**Límite honesto:** con cerca de la mitad de los UMI procedentes del fondo y una profundidad de 700–2.000 UMI por célula, esta tabla sirve para **descartar** receptores (los 32 que no aparecen en ninguna célula difícilmente son dianas útiles en riñón cefálico) y para **priorizar** los que muestran enriquecimiento claro en un tipo celular. No sirve para afirmar que un receptor con detección baja esté ausente de verdad.
"""
open("REPORT.md","a").write(add)
for f in ["REPORT.md","receptores_expresion.csv","receptores_por_tipo.png",
          "riñon_cefalico_integrado.cells.json","riñon_cefalico_integrado.cells.json.still.png"]:
    dst={"REPORT.md":"inventario_qc_singlecell.md","riñon_cefalico_integrado.cells.json":"mapa_integrado.cells.json",
         "riñon_cefalico_integrado.cells.json.still.png":"mapa_integrado.cells.json.still.png"}.get(f,f)
    shutil.copy(f,d+dst)
import os; print(sorted(os.listdir(d)))

