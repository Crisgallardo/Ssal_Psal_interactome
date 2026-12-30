#!/usr/bin/env python3
# Claude Science — the python cells of one conversation, exported 2026-12-29 22:47 UTC
# assembled by Claude Science from its record of each cell (the cell's code as read back after it ran) — the code that RAN, nothing re-derived but for ACCOUNT-ID-REMOVED, which stands for an account's folder in a path, and for a cell marked kept, which stands indented inside try/except and ends with the statement that failed; run it top to bottom in one interpreter

# ── cell 1 · run_gpktkfp37kapt1skxvhsnf5jkr · succeeded ─────────────────────────────────────────────
import os, urllib.request, json
print(os.getcwd())
print([p for p in os.listdir('.')])
try:
    r = urllib.request.urlopen("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi?retmode=json", timeout=30).read()
    print("NCBI OK", len(r))
except Exception as e:
    print("NCBI FAIL", type(e).__name__, e)
try:
    r = urllib.request.urlopen("https://rest.uniprot.org/uniprotkb/P04637.json", timeout=30).read()
    print("UniProt OK", len(r))
except Exception as e:
    print("UniProt FAIL", type(e).__name__, e)

# ── cell 2 · run_06qbefh24hqw01hmqbgv7b6czp · succeeded ─────────────────────────────────────────────
import pandas as pd, urllib.request, urllib.parse, json, time, re, os
PF = "/mnt/project-files"
fin = pd.read_csv(f"{PF}/cofolding_set_final.csv")
pri = pd.read_csv(f"{PF}/cofolding_candidatos_priorizados.csv")
print(fin.shape, fin.columns.tolist())
print(fin[['gen_ref','origen','familia','tier0']].to_string())
# panel ones: map gen_ref -> UniProt entry
m = pri.set_index('gen_panel')['entry'].to_dict()
fin['entry'] = fin['gen_ref'].map(m)
print(fin[['gen_ref','entry','origen']].to_string())

# ── cell 3 · run_0p5pgwskpyt0yee1780rxdcgdg · succeeded ─────────────────────────────────────────────
import urllib.request, urllib.parse, json, time, re

EUT="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(url, tries=4):
    for i in range(tries):
        try:
            return urllib.request.urlopen(url, timeout=60).read().decode()
        except Exception as e:
            if i==tries-1: raise
            time.sleep(2*(i+1))

def read_fasta(txt):
    d={}; k=None
    for line in txt.splitlines():
        if line.startswith('>'):
            k=line[1:]; d[k]=[]
        elif k is not None: d[k].append(line.strip())
    return {k:''.join(v) for k,v in d.items()}

# --- 12 del panel: desde el FASTA existente
pan = read_fasta(open(f"{PF}/paso3/fasta/ssalar_receptores_216.faa").read())
pan_by_entry = {h.split()[0]: s for h,s in pan.items()}
hdr_by_entry = {h.split()[0]: h for h in pan}

# --- 11 externos: resolver gen -> proteina RefSeq en NCBI
externos = fin.loc[fin['entry'].isna(),'gen_ref'].tolist()
gene_ids = {}
for g in externos:
    term = urllib.parse.quote(f'{g}[Gene Name] AND txid8030[Organism]')
    j = json.loads(get(EUT+f"esearch.fcgi?db=gene&term={term}&retmode=json"))
    gene_ids[g] = j['esearchresult']['idlist']
    time.sleep(0.4)
for g,v in gene_ids.items(): print(g, v)

# ── cell 4 · run_w72kbbpetmqk22pgrf6jhksvws · failed — kept as far as the statement that failed in the chat, since later cells may use what it set before that; a re-run prints its error and goes on ──
try:
    ext_seqs={}; ext_acc={}
    for g,ids in gene_ids.items():
        gid=ids[0]
        j=json.loads(get(EUT+f"elink.fcgi?dbfrom=gene&db=protein&id={gid}&retmode=json"))
        accs=[]
        for ls in j['linksets']:
            for lsd in ls.get('linksetdbs',[]):
                if lsd['dbto']=='protein': accs += lsd['links']
        accs=list(dict.fromkeys(accs))
        fa = get(EUT+f"efetch.fcgi?db=protein&id={','.join(accs[:40])}&rettype=fasta&retmode=text")
        d = read_fasta(fa)
        # quedarse con RefSeq XP_/NP_ mas largo
        cand = {h:s for h,s in d.items() if re.match(r'^(XP_|NP_)', h.split()[0])}
        if not cand: cand=d
        h = max(cand, key=lambda k: len(cand[k]))
        ext_seqs[g]=cand[h]; ext_acc[g]=h.split()[0]
        print(f"{g:14s} {h.split()[0]:18s} L={len(cand[h]):5d}  n_prot={len(d)}  {' '.join(h.split()[1:])[:70]}")
        time.sleep(0.4)
except Exception:
    __import__("builtins").print("cell 4 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ── cell 5 · run_mgk24nfr9g8gc484sptn6wzc22 · succeeded ─────────────────────────────────────────────
ext_seqs={}; ext_acc={}; ext_prod={}; sin_prot=[]
for g,ids in gene_ids.items():
    gid=ids[0]
    j=json.loads(get(EUT+f"elink.fcgi?dbfrom=gene&db=protein&id={gid}&retmode=json"))
    accs=[]
    for ls in j['linksets']:
        for lsd in ls.get('linksetdbs',[]):
            if lsd['dbto']=='protein': accs += lsd['links']
    accs=list(dict.fromkeys(accs))
    if not accs:
        sin_prot.append(g); print(f"{g:14s} SIN PROTEINA ENLAZADA (gene {gid})"); time.sleep(0.4); continue
    fa = get(EUT+f"efetch.fcgi?db=protein&id={','.join(accs[:40])}&rettype=fasta&retmode=text")
    d = read_fasta(fa)
    cand = {h:s for h,s in d.items() if re.match(r'^(XP_|NP_)', h.split()[0])} or d
    h = max(cand, key=lambda k: len(cand[k]))
    ext_seqs[g]=cand[h]; ext_acc[g]=h.split()[0]
    ext_prod[g]=' '.join(h.split()[1:]).replace(' [Salmo salar]','')
    print(f"{g:14s} {h.split()[0]:18s} L={len(cand[h]):5d}  n={len(d)}  {ext_prod[g][:65]}")
    time.sleep(0.4)
print("sin proteina:", sin_prot)

# ── cell 6 · run_bhz8n9413wdc0q5ypjst6nq5vs · succeeded ─────────────────────────────────────────────
j=json.loads(get(EUT+"esummary.fcgi?db=gene&id=106596487&retmode=json"))
r=j['result']['106596487']
for k in ['name','description','status','currentid','otheraliases','summary','genomicinfo','nomenclaturesymbol','chromosome']:
    print(k,'=',r.get(k))
# tambien los otros dos sospechosos de anotacion cambiada
for gid in ['106567480','123732929']:
    rr=json.loads(get(EUT+f"esummary.fcgi?db=gene&id={gid}&retmode=json"))['result'][gid]
    print(gid, rr.get('name'), '|', rr.get('description'), '| status=', rr.get('status'))

# ── cell 7 · run_vxrb5e6j4cppm0cxjj92yh02pn · succeeded ─────────────────────────────────────────────
for term in ['LOC106596487[All Fields]','LOC106596487[Gene Name]']:
    j=json.loads(get(EUT+f"esearch.fcgi?db=protein&term={urllib.parse.quote(term)}&retmode=json"))
    print(term, j['esearchresult']['count'], j['esearchresult']['idlist'][:10])
# region genomica, por si hay que traducir el ORF
reg = get(EUT+"efetch.fcgi?db=nuccore&id=NC_059448.1&rettype=fasta&retmode=text&seq_start=57137041&seq_stop=57138241&strand=1")
g=list(read_fasta(reg).values())[0]
print(len(g)); print(g[:80])

# ── cell 8 · run_vzp4bwtcw6qwj4jb0g6s3npz98 · succeeded ─────────────────────────────────────────────
CODON={}
bases='TCAG'; aas='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
i=0
for b1 in bases:
    for b2 in bases:
        for b3 in bases:
            CODON[b1+b2+b3]=aas[i]; i+=1
def rc(s): return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
def tr(s): return ''.join(CODON.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))

best=None
for strand,seq in [('+',g),('-',rc(g))]:
    for f in range(3):
        p=tr(seq[f:])
        for m in re.finditer(r'M[^*]*', p):
            if best is None or len(m.group())>len(best[0]):
                best=(m.group(), strand, f, m.start())
orf, strand, f, st = best
print(f"ORF mas largo: {len(orf)} aa, hebra {strand}, marco {f}")
print(orf)

# ── cell 9 · run_jhrww2cbazv7gyxjqtdxmx9e2f · succeeded ─────────────────────────────────────────────
reg2 = get(EUT+"efetch.fcgi?db=nuccore&id=NC_059448.1&rettype=fasta&retmode=text&seq_start=57136300&seq_stop=57139000&strand=1")
g2=list(read_fasta(reg2).values())[0]
best=None
for strand,seq in [('+',g2),('-',rc(g2))]:
    for f in range(3):
        p=tr(seq[f:])
        for m in re.finditer(r'M[^*]*', p):
            if best is None or len(m.group())>len(best[0]): best=(m.group(),strand,f)
print(len(best[0]), best[1], best[2]); print(best[0])

# ── cell 10 · run_g29cpfztezyej9rexw73mx7xx9 · failed — left out: it did not succeed, so a re-run skips it ──

# ── cell 11 · run_g8jksgb9zykd83m941hjc943by · cancelled — left out: it did not succeed, so a re-run skips it ──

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

# ── Python restarted. Earlier variables are gone. This file is missing a cell that ran in this Python session. If you re-run the file, the cells below may give different results ──
__variables__(keep=0, names="EUT PF accs bases best cand d e f fa fin get gid h i ids j k ls m p pan pri r read_fasta seq term v", back=0)

# ── cell 12 · run_kc8ecb94qn75gv7gk64bchyhby · succeeded ────────────────────────────────────────────
import os, re, json, time, urllib.request, urllib.parse, urllib.error
import pandas as pd
PF="/mnt/project-files"; W=os.environ.get("CS_WORKDIR", os.getcwd())
CACHE=os.path.join(W,".cache"); os.makedirs(CACHE, exist_ok=True)
EUT="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"; UP="https://rest.uniprot.org/"
def get(url, tries=4, pause=1.5):
    last=None
    for i in range(tries):
        try: return urllib.request.urlopen(url, timeout=90).read().decode()
        except Exception as e:
            last=e; time.sleep(pause*(i+1))
    raise last
def read_fasta(txt):
    d={}; k=None
    for l in txt.splitlines():
        if l.startswith('>'): k=l[1:]; d[k]=[]
        elif k is not None: d[k].append(l.strip())
    return {k:''.join(v) for k,v in d.items()}

fin=pd.read_csv(f"{PF}/cofolding_set_final.csv")
pri=pd.read_csv(f"{PF}/cofolding_candidatos_priorizados.csv")
fin['entry']=fin['gen_ref'].map(pri.set_index('gen_panel')['entry'].to_dict())

CJ=os.path.join(CACHE,"host23_seqs.json")
if os.path.exists(CJ):
    H=json.load(open(CJ))
else:
    pan=read_fasta(open(f"{PF}/paso3/fasta/ssalar_receptores_216.faa").read())
    pan_seq={h.split()[0]:s for h,s in pan.items()}
    H={}
    for _,r in fin.iterrows():
        g=r['gen_ref']
        if isinstance(r['entry'],str):
            H[g]={"fuente":"UniProt(paso2)","acc":r['entry'],"seq":pan_seq[r['entry']],"producto":r['anotacion']}
        else:
            if g=='LOC106596487':
                continue
            term=urllib.parse.quote(f'{g}[Gene Name] AND txid8030[Organism]')
            gid=json.loads(get(EUT+f"esearch.fcgi?db=gene&term={term}&retmode=json"))['esearchresult']['idlist'][0]
            j=json.loads(get(EUT+f"elink.fcgi?dbfrom=gene&db=protein&id={gid}&retmode=json"))
            accs=[]
            for ls in j['linksets']:
                for d2 in ls.get('linksetdbs',[]):
                    if d2['dbto']=='protein': accs+=d2['links']
            accs=list(dict.fromkeys(accs))
            fa=read_fasta(get(EUT+f"efetch.fcgi?db=protein&id={','.join(accs[:40])}&rettype=fasta&retmode=text"))
            cand={h:s for h,s in fa.items() if re.match(r'^(XP_|NP_)',h.split()[0])} or fa
            h=max(cand,key=lambda k: len(cand[k]))
            H[g]={"fuente":"RefSeq(NCBI)","acc":h.split()[0],"seq":cand[h],
                  "producto":' '.join(h.split()[1:]).replace(' [Salmo salar]','')}
            time.sleep(0.4)
    # gen retirado: ORF traducido del genoma
    H['LOC106596487']={"fuente":"ORF traducido (modelo NCBI retirado)","acc":"NC_059448.1:57137140-57138141",
        "producto":"complement C1q-like protein 2 (modelo retirado)",
        "seq":"MEATLTASECQVEEQKDLLLSLRATVEKQSSALQELRATVEELKRENRERPKVAFSASLSETKGPYNTDITLVYKHVFTNTGNAYSPVTGIFKAPVSGIYYFRYTAFGFTSKHRRVSLYKGGQLMVTVTDHSTPHDGEDSGSNGVTLQLKEGEEVYTRLKAEHQVYDDGAHHTTFTGFLICA"}
    json.dump(H, open(CJ,'w'))
print(len(H), "secuencias del hospedador")
for g in fin['gen_ref']:
    print(f"{g:14s} {H[g]['acc']:22s} L={len(H[g]['seq']):5d}  {H[g]['fuente']}")

# ── cell 13 · run_a35gv2ya2ms6erczk8w0wv8dkz · succeeded ────────────────────────────────────────────
def up_entry(acc):
    try: return json.loads(get(UP+f"uniprotkb/{acc}.json"))
    except Exception as e: return None
def up_by_refseq(xp):
    q=urllib.parse.quote(f'xref:refseq-{xp.split(".")[0]} AND taxonomy_id:8030')
    try:
        r=json.loads(get(UP+f"uniprotkb/search?query={q}&format=json&size=5"))
        return r.get('results',[])
    except Exception: return []

UPF={}
for g,h in H.items():
    acc=h['acc']
    if h['fuente'].startswith('UniProt'):
        e=up_entry(acc)
    elif h['fuente'].startswith('RefSeq'):
        rs=up_by_refseq(acc)
        e=None
        for c in rs:
            if c['sequence']['value']==h['seq']: e=c; break
        if e is None and rs: e=rs[0]
    else:
        e=None
    UPF[g]=e
    feats = [] if e is None else [(f['type'], f['location']['start'].get('value'), f['location']['end'].get('value'), f.get('description','')) for f in e.get('features',[]) if f['type'] in ('Signal','Transmembrane','Topological domain','Chain','Domain','Glycosylation')]
    sig=[f for f in feats if f[0]=='Signal']; tm=[f for f in feats if f[0]=='Transmembrane']
    same = (e is not None and e['sequence']['value']==h['seq'])
    print(f"{g:14s} up={ (e['primaryAccession'] if e else '-'):12s} idem_seq={same}  SP={sig}  nTM={len(tm)} {[ (t[1],t[2]) for t in tm]}")
    time.sleep(0.3)

# ── cell 14 · run_sjreyghftrv8zmxvadcav08qbj · succeeded ────────────────────────────────────────────
def feats(e, types):
    if e is None: return []
    out=[]
    for f in e.get('features',[]):
        if f['type'] in types:
            out.append((f['type'], f['location']['start'].get('value'), f['location']['end'].get('value'), f.get('description','')))
    return out

rows=[]
for g in fin['gen_ref']:
    h=H[g]; e=UPF.get(g)
    seq=h['seq']; L=len(seq)
    upacc = e['primaryAccession'] if e else None
    upL = len(e['sequence']['value']) if e else None
    idem = bool(e) and e['sequence']['value']==seq
    sp=feats(e,('Signal',)); tm=feats(e,('Transmembrane',)); dom=feats(e,('Domain',))
    rows.append(dict(gen=g, acc=h['acc'], L=L, up=upacc, upL=upL, idem=idem,
                     sp=sp[0][2] if sp else None, ntm=len(tm), tm=[(t[1],t[2]) for t in tm],
                     ndom=len(dom)))
    if not idem and e is not None:
        print(f"  DIFERENTE: {g} RefSeq {h['acc']} L={L} vs UniProt {upacc} L={upL}")
t=pd.DataFrame(rows)
print(t[['gen','acc','L','up','upL','idem','sp','ntm','ndom']].to_string(index=False))
print()
for g in ['stab1','stab2','LOC106575134','LOC106588086','LOC106602819','c7b','LOC106579454','LOC123732929']:
    e=UPF.get(g)
    print(g, '->', feats(e,('Domain','Repeat'))[:40])

# ── cell 15 · run_xv3q04w71fs8xg648qd3zkv57j · succeeded ────────────────────────────────────────────
psal=read_fasta(open(f"{PF}/paso3/fasta/psalmonis_surfaceome_core181.faa").read())
P={}
for h,s in psal.items():
    acc=h.split()[0]
    meta=dict(re.findall(r'(\w+)=("[^"]*"|\S+)', h))
    P[acc]={"seq":s,"clase":meta.get('clase','').strip('"'),"product":meta.get('product','').strip('"'),"L":len(s)}
import numpy as np
Ls=np.array([v['L'] for v in P.values()])
print(len(P), "proteinas del patogeno; largo min/med/max:", Ls.min(), int(np.median(Ls)), Ls.max())
print(pd.Series([v['clase'] for v in P.values()]).value_counts().to_string())

# UniProt por lotes: xref:refseq-WP_xxxxx
accs=list(P.keys()); upmap={}
for i in range(0,len(accs),20):
    chunk=accs[i:i+20]
    q=" OR ".join(f'xref:refseq-{a.split(".")[0]}' for a in chunk)
    url=UP+"uniprotkb/search?query="+urllib.parse.quote(f"({q})")+"&format=json&size=500&fields=accession,sequence,ft_signal,ft_transmem,xref_refseq"
    try:
        r=json.loads(get(url))
    except Exception as e:
        print("fallo lote", i, e); continue
    for res in r.get('results',[]):
        sq=res['sequence']['value']
        for a,v in P.items():
            if v['seq']==sq and a not in upmap:
                upmap[a]=res
    time.sleep(0.3)
print("con entrada UniProt coincidente:", len(upmap), "/", len(P))

# ── cell 16 · run_0s7gbpdkfr2sza1h9na1yknbxd · succeeded ────────────────────────────────────────────
test=[a for a,v in P.items() if v['clase']=='SEC'][:4]+[a for a,v in P.items() if v['clase']=='OMP'][:2]
gp=get(EUT+f"efetch.fcgi?db=protein&id={','.join(test)}&rettype=gp&retmode=text")
for blk in gp.split('//\n'):
    if 'ACCESSION' not in blk: continue
    acc=re.search(r'VERSION\s+(\S+)',blk)
    print("==", acc.group(1) if acc else '?')
    for m in re.finditer(r'^\s{5}(\S+)\s+(\S+)', blk, re.M):
        print("   ", m.group(1), m.group(2))

# ── cell 17 · run_ydg7xx78pykyhjmn9x78w0x7wm · succeeded ────────────────────────────────────────────
KD=dict(A=1.8,R=-4.5,N=-3.5,D=-3.5,C=2.5,Q=-3.5,E=-3.5,G=-0.4,H=-3.2,I=4.5,L=3.8,K=-3.9,
        M=1.9,F=2.8,P=-1.6,S=-0.8,T=-0.7,W=-0.9,Y=-1.3,V=4.2,X=0.0,U=0.0,B=-3.5,Z=-3.5,J=4.0,O=0.0)
def kd(s): return sum(KD.get(c,0) for c in s)/max(1,len(s))

def pred_sp(seq, maxpos=40):
    """von Heijne simplificado: region-h hidrofobica + motivo A-X-A. Devuelve (corte, confianza)."""
    s=seq[:maxpos+10]
    best=None
    for start in range(3, 20):
        for w in range(7, 20):
            h=s[start:start+w]
            if len(h)<w: break
            if any(c in 'DEKRHPNQ' for c in h): continue
            if kd(h) < 1.70: continue
            hend=start+w
            for c in range(hend+1, min(hend+9, len(s))+1):
                if c < 15 or c > maxpos: continue
                m1=s[c-1]; m3=s[c-3] if c>=3 else 'X'
                if m1 in 'AGS' and m3 in 'AGSVTCIL':
                    sc = kd(h)*w/10 + (2.0 if m1=='A' else 1.0) + (1.0 if m3=='A' else 0.3)
                    if best is None or sc>best[1]: best=(c, sc, kd(h), w)
    if best is None: return (None, 0.0)
    conf = 'alta' if best[1] >= 4.5 else 'media'
    return (best[0], conf)

def pred_tm(seq, lo=0, hi=None, w=21, thr=1.6):
    """Ventana KD; devuelve lista de (ini,fin) 1-based de helices TM candidatas."""
    hi = len(seq) if hi is None else hi
    sc=[kd(seq[i:i+w]) for i in range(lo, max(lo, hi-w+1))]
    out=[]; i=0
    while i < len(sc):
        if sc[i] >= thr:
            j=i
            while j+1 < len(sc) and sc[j+1] >= thr: j+=1
            k=max(range(i,j+1), key=lambda x: sc[x])
            out.append((lo+k+1, lo+k+w)); i=j+1
        else: i+=1
    return out

# --- validacion rapida contra las SP anotadas en UniProt de los receptores
val=[]
for g,e in UPF.items():
    if e is None: continue
    sp=[f for f in e.get('features',[]) if f['type']=='Signal']
    if not sp: continue
    tru=sp[0]['location']['end']['value']
    pr,cf=pred_sp(e['sequence']['value'])
    val.append((g,tru,pr,cf))
for v in val: print(f"  {v[0]:14s} UniProt={v[1]:3d}  predicho={str(v[2]):4s} ({v[3]})")
ok=sum(1 for v in val if v[2] is not None and abs(v[2]-v[1])<=3)
print(f"dentro de +-3 aa: {ok}/{len(val)}")

# ── cell 18 · run_br66qke8m4a5hf4m2z1symq39v · succeeded ────────────────────────────────────────────
import gzip, base64
recs=[]
for a,v in P.items(): recs.append((f"psal|{a}", v['seq']))
for g,v in H.items(): recs.append((f"host|{g}", v['seq']))
fa="".join(f">{n}\n{s}\n" for n,s in recs)
print(len(recs), "secuencias,", len(fa), "bytes de FASTA")
b=base64.b64encode(gzip.compress(fa.encode())).decode()
print("payload base64:", len(b), "bytes")
open(os.path.join(CACHE,"tmbed_payload.b64"),"w").write(b)
print(b[:60])

# ── cell 19 · run_hvnrpkpy37hyqsrqgahfjpcn2x · succeeded ────────────────────────────────────────────
psal_accs=list(P.keys())
host_ncbi={g:v['acc'] for g,v in H.items() if v['fuente']=='RefSeq(NCBI)'}
host_up={g:v['acc'] for g,v in H.items() if v['fuente'].startswith('UniProt')}
print("PSAL =", json.dumps(psal_accs))
print()
print("HOST_NCBI =", json.dumps(host_ncbi))
print()
print("HOST_UP =", json.dumps(host_up))
print()
print("ORF182 =", repr(H['LOC106596487']['seq']))

# ── cell 20 · run_k0c9kxncrd0hwc99yfqfcmgqef · succeeded ────────────────────────────────────────────
val2=[]
for a,e in upmap.items():
    sp=[f for f in e.get('features',[]) if f['type']=='Signal']
    if not sp: continue
    tru=sp[0]['location']['end']['value']
    pr,cf=pred_sp(P[a]['seq'])
    val2.append((a,P[a]['clase'],tru,pr,cf))
print(f"entradas UniProt del patogeno con SP anotado: {len(val2)}")
d=[abs(v[3]-v[2]) for v in val2 if v[3] is not None]
print("predichas:", len(d), "| dentro de +-2:", sum(1 for x in d if x<=2), "| +-5:", sum(1 for x in d if x<=5), "| sin prediccion:", sum(1 for v in val2 if v[3] is None))
for v in val2[:25]: print(f"  {v[0]:17s} {v[1]:4s} UniProt={v[2]:3d} pred={str(v[3]):5s} {v[4]}")
# cuantas del total tendrian SP predicho
tot={a:pred_sp(v['seq']) for a,v in P.items()}
import collections
print(collections.Counter([('sin SP' if c==0.0 else c) for _,c in tot.values()]))
print("por clase:")
for cl in ['SEC','OMP','MPS']:
    sub=[a for a,v in P.items() if v['clase']==cl]
    print(f"  {cl}: {sum(1 for a in sub if tot[a][0])}/{len(sub)} con SP predicho")

# ── cell 21 · run_kmbf5jm8h68h8tb29vc78nh21s · succeeded ────────────────────────────────────────────
def fetch_one(db, term, maxL=450):
    j=json.loads(get(EUT+f"esearch.fcgi?db={db}&term={urllib.parse.quote(term)}&retmode=json&retmax=20"))
    ids=j['esearchresult']['idlist']
    if not ids: return None
    fa=read_fasta(get(EUT+f"efetch.fcgi?db={db}&id={','.join(ids)}&rettype=fasta&retmode=text"))
    cand={h:s for h,s in fa.items() if len(s)<=maxL}
    if not cand: return None
    h=max(cand,key=lambda k: len(cand[k]))
    return h.split()[0], ' '.join(h.split()[1:]), cand[h]

cito = ["50S ribosomal protein L4","30S ribosomal protein S3","adenylate kinase",
        "dihydrofolate reductase","thymidylate kinase","ribonuclease HII",
        "nucleoside diphosphate kinase","peptidyl-tRNA hydrolase","orotate phosphoribosyltransferase",
        "ribosome-recycling factor"]
NEG={}
for t in cito:
    r=fetch_one("protein", f'txid1238[Organism] AND "{t}"[Protein Name] AND refseq[filter]')
    if r: NEG[f"neg_cito_{r[0]}"]={"acc":r[0],"desc":r[1],"seq":r[2],"tipo":"citoplasmica_P.salmonis"}
    else: print("falta:", t)
    time.sleep(0.4)
bsub = ["S-layer protein","flagellin","penicillin-binding protein","peptidoglycan endopeptidase","spore coat protein"]
for t in bsub:
    r=fetch_one("protein", f'txid224308[Organism] AND "{t}"[Protein Name] AND refseq[filter]')
    if r: NEG[f"neg_bsub_{r[0]}"]={"acc":r[0],"desc":r[1],"seq":r[2],"tipo":"superficie_B.subtilis"}
    else: print("falta bsub:", t)
    time.sleep(0.4)
for k,v in NEG.items(): print(f"{k:28s} L={len(v['seq']):4d}  {v['desc'][:60]}")
print(len(NEG))

# ── cell 22 · run_pzas5g98tsv8daq7dzbdk595t4 · succeeded ────────────────────────────────────────────
mas_cito=["50S ribosomal protein L5","triose-phosphate isomerase"]
for t in mas_cito:
    r=fetch_one("protein", f'txid1238[Organism] AND "{t}"[Protein Name] AND refseq[filter]')
    if r: NEG[f"neg_cito_{r[0]}"]={"acc":r[0],"desc":r[1],"seq":r[2],"tipo":"citoplasmica_P.salmonis"}
    else: print("falta", t)
    time.sleep(0.4)
# superficie de un organismo no relacionado (Bacillus subtilis 168, Gram+)
for t in ["flagellin","YqfA","sortase","cell wall-binding protein","lipoprotein","peptidoglycan-binding protein"]:
    if sum(1 for v in NEG.values() if v['tipo'].startswith('superficie'))>=5: break
    r=fetch_one("protein", f'txid224308[Organism] AND {t}[All Fields] AND refseq[filter]', maxL=420)
    if r and f"neg_bsub_{r[0]}" not in NEG:
        NEG[f"neg_bsub_{r[0]}"]={"acc":r[0],"desc":r[1],"seq":r[2],"tipo":"superficie_B.subtilis"}
    time.sleep(0.4)
# barajadas: 6 proteinas reales del patogeno con la secuencia permutada (misma composicion y largo)
import random
random.seed(20261229)
sel=[a for a,v in P.items() if 150<=v['L']<=400][:60]
for a in random.sample(sel, 6):
    s=list(P[a]['seq']); random.shuffle(s)
    NEG[f"neg_shuf_{a}"]={"acc":f"shuffled({a})","desc":"secuencia permutada, misma composicion","seq":''.join(s),"tipo":"permutada"}
for k,v in NEG.items(): print(f"{k:30s} {v['tipo']:26s} L={len(v['seq']):4d} {v['desc'][:45]}")
print(len(NEG), "senuelos")

# ── cell 23 · run_aevb6st43km9wde61jf5g1gc9e · failed — left out: it did not succeed, so a re-run skips it ──

# ── cell 24 · run_86acex4hqrkaxesnsq45jdj5cd · succeeded ────────────────────────────────────────────
for g in ['LOC106567480','LOC100136447','LOC106596487']:
    s=H[g]['seq']
    print(g, len(s), H[g]['producto'])
    print("   SP:", pred_sp(s), " TM:", pred_tm(s))
    print("   N-term:", s[:45])

# ── cell 25 · run_eg39acdxjh27jpsp76n072wxj4 · succeeded ────────────────────────────────────────────
TOP = {}   # gen -> dict(topologia, sp, tm, ecto_ini, ecto_fin, fuente_topologia)
for g in fin['gen_ref']:
    e=UPF.get(g); s=H[g]['seq']; L=len(s)
    if e is not None and e['sequence']['value']==s:
        sp=[f['location']['end']['value'] for f in e['features'] if f['type']=='Signal']
        tm=[(f['location']['start']['value'], f['location']['end']['value']) for f in e['features'] if f['type']=='Transmembrane']
        src='UniProt '+e['primaryAccession']
    else:
        sp=[]; tm=[]; src=None
    if src is None:
        p,_=pred_sp(s); t=pred_tm(s)
        sp=[p] if p else []
        # descartar la "TM" que es en realidad el PS
        t=[x for x in t if not (sp and x[0] <= sp[0]+4)]
        tm=t; src='predicho (ventana Kyte-Doolittle)'
    spend=sp[0] if sp else 0
    if len(tm)>=3:
        topo='politopica'; ini,fin=1,L
    elif len(tm)==1:
        a,b=tm[0]
        if a <= max(60, spend+40) and not sp:
            topo='tipo II (N-term citoplasmico)'; ini,fin=b+1,L
        else:
            topo='tipo I (TM C-terminal)'; ini,fin=spend+1,a-1
    else:
        topo='secretada / sin TM'; ini,fin=spend+1,L
    if fin-ini+1 < 50: topo+=' [REVISAR]'; ini,fin=1,L
    TOP[g]=dict(topologia=topo, sp=spend, tm=tm, ini=ini, fin=fin, fuente=src, L=L)
    print(f"{g:14s} L={L:5d} SP={spend:3d} nTM={len(tm)} {topo:32s} ecto={ini}-{fin} ({fin-ini+1} aa)  [{src}]")

# ── cell 26 · run_t2t8npcjdc1jka23ne3sjzkpf0 · failed — kept as far as the statement that failed in the chat, since later cells may use what it set before that; a re-run prints its error and goes on ──
try:
    for g in fin['gen_ref']:
        d=TOP[g]
        if len(d['tm'])==1 and d['sp']==0 and d['tm'][0][0] <= 120 and d['topologia'].startswith('tipo I'):
            a,b=d['tm'][0]
            d['topologia']='tipo II (N-term citoplasmico)'; d['ini'],d['fin']=b+1,d['L']
            print("corregido a tipo II:", g, f"ecto={d['ini']}-{d['fin']} ({d['fin']-d['ini']+1} aa)")
except Exception:
    __import__("builtins").print("cell 26 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ── cell 27 · run_n7kpc9mek3ntx2hcxsmpc0v04g · succeeded ────────────────────────────────────────────
SET=pd.read_csv(f"{PF}/cofolding_set_final.csv")
SET['entry']=SET['gen_ref'].map(pri.set_index('gen_panel')['entry'].to_dict())
GENES=SET['gen_ref'].tolist()
for g in GENES:
    d=TOP[g]
    if len(d['tm'])==1 and d['sp']==0 and d['tm'][0][0] <= 120 and d['topologia'].startswith('tipo I'):
        a,b=d['tm'][0]
        d['topologia']='tipo II (N-term citoplasmico)'; d['ini'],d['fin']=b+1,d['L']
        print("corregido a tipo II:", g, f"ecto={d['ini']}-{d['fin']} ({d['fin']-d['ini']+1} aa)")
print()
for g in GENES:
    d=TOP[g]; print(f"  {g:14s} {d['topologia'][:26]:28s} {d['fin']-d['ini']+1:5d} aa")

# ── cell 28 · run_dspf76q2kbcs65089hamsf98jz · succeeded ────────────────────────────────────────────
MAXF=680; OVER=20
def fragmentar(g):
    d=TOP[g]; e=UPF.get(g); ini,fin_=d['ini'],d['fin']
    doms=[]
    if e is not None:
        for f in e.get('features',[]):
            if f['type'] in ('Domain','Repeat'):
                a,b=f['location']['start']['value'], f['location']['end']['value']
                if b>=ini and a<=fin_: doms.append((max(a,ini),min(b,fin_),f.get('description','')))
    doms.sort()
    if fin_-ini+1 <= MAXF: return [(ini,fin_,'ectodominio completo')]
    if not doms:
        # sin dominios: cortes regulares con solape
        n=-(-(fin_-ini+1)//MAXF); step=(fin_-ini+1)//n
        return [(max(ini,ini+i*step-OVER), min(fin_, ini+(i+1)*step+OVER), f'corte regular {i+1}/{n}') for i in range(n)]
    frags=[]; cur=[doms[0]]
    for dd in doms[1:]:
        if dd[1]-cur[0][0]+1 > MAXF: frags.append(cur); cur=[dd]
        else: cur.append(dd)
    frags.append(cur)
    out=[]
    for i,grp in enumerate(frags):
        a=max(ini, grp[0][0]-OVER)
        b=min(fin_, grp[-1][1]+OVER)
        if i==0: a=ini
        if i==len(frags)-1: b=fin_
        etq=', '.join(dict.fromkeys(x[2] for x in grp))
        out.append((a,b,etq[:70]))
    return out

CH=[]   # cadenas del hospedador
for g in GENES:
    d=TOP[g]; s=H[g]['seq']
    fr=fragmentar(g)
    for i,(a,b,etq) in enumerate(fr):
        cid = f"host_{g.replace('/','-')}" + (f"_f{i+1}" if len(fr)>1 else "")
        CH.append(dict(chain_id=cid, gen=g, acc=H[g]['acc'], fuente_seq=H[g]['fuente'],
                       producto=H[g]['producto'], topologia=d['topologia'], fuente_topologia=d['fuente'],
                       sp_fin=d['sp'], tm=';'.join(f"{x[0]}-{x[1]}" for x in d['tm']),
                       L_total=d['L'], ecto=f"{d['ini']}-{d['fin']}",
                       frag_ini=a, frag_fin=b, L_frag=b-a+1, dominios=etq,
                       n_frag=len(fr), tier0=bool(SET.set_index('gen_ref').loc[g,'tier0']) if str(SET.set_index('gen_ref').loc[g,'tier0'])!='panel curado' else False,
                       origen=SET.set_index('gen_ref').loc[g,'origen'],
                       seq=s[a-1:b]))
hc=pd.DataFrame(CH)
print(len(hc), "cadenas del hospedador")
print(hc[['chain_id','L_total','ecto','frag_ini','frag_fin','L_frag','dominios']].to_string(index=False))

# ── cell 29 · run_ej79sm1n8wxs16j5nt54nghha7 · succeeded ────────────────────────────────────────────
def fragmentar(g, MAXF=700, OVER=20):
    d=TOP[g]; e=UPF.get(g); ini,fin_=d['ini'],d['fin']
    if fin_-ini+1 <= MAXF: return [(ini,fin_,'ectodominio completo')]
    doms=[]
    if e is not None:
        for f in e.get('features',[]):
            if f['type'] in ('Domain','Repeat'):
                a,b=f['location']['start']['value'], f['location']['end']['value']
                if b>=ini and a<=fin_: doms.append((max(a,ini),min(b,fin_),f.get('description','')))
    doms=sorted(set(doms))
    out=[]; cur=ini
    while cur <= fin_:
        lim = cur + MAXF - 1
        if lim >= fin_:
            out.append((cur, fin_)); break
        dentro=[x for x in doms if x[0] >= cur and x[1] <= lim]
        if dentro:
            ult = max(x[1] for x in dentro)
            sig = [x[0] for x in doms if x[0] > ult]
            corte = (ult + min(sig))//2 if sig else ult
            corte = min(max(corte, cur+120), fin_)
        else:
            corte = lim
        out.append((cur, corte))
        cur = max(corte - OVER + 1, cur + 1)
    # etiquetas de dominio por fragmento
    res=[]
    for a,b in out:
        et=', '.join(dict.fromkeys(x[2] for x in doms if x[1]>=a and x[0]<=b)) or 'sin dominio anotado'
        res.append((a,b,et[:70]))
    return res

CH=[]
S2=SET.set_index('gen_ref')
for g in GENES:
    d=TOP[g]; s=H[g]['seq']; fr=fragmentar(g)
    for i,(a,b,etq) in enumerate(fr):
        cid=f"host_{g.replace('/','-')}"+(f"_f{i+1}" if len(fr)>1 else "")
        CH.append(dict(chain_id=cid, gen=g, acc=H[g]['acc'], fuente_seq=H[g]['fuente'],
            producto=H[g]['producto'], topologia=d['topologia'], fuente_topologia=d['fuente'],
            sp_fin=d['sp'], tm=';'.join(f"{x[0]}-{x[1]}" for x in d['tm']), L_total=d['L'],
            ecto=f"{d['ini']}-{d['fin']}", frag_ini=a, frag_fin=b, L_frag=b-a+1,
            dominios=etq, n_frag=len(fr), tier0=S2.loc[g,'tier0'], origen=S2.loc[g,'origen'],
            seq=s[a-1:b]))
hc=pd.DataFrame(CH)
print(len(hc), "cadenas del hospedador; largo max", hc['L_frag'].max())
print(hc[['chain_id','L_total','ecto','frag_ini','frag_fin','L_frag','dominios']].to_string(index=False))

# ── cell 30 · run_n5amgwqepkj5p7zs2srswkyn6v · succeeded ────────────────────────────────────────────
PC=[]
for a,v in P.items():
    sp_up=None
    e=upmap.get(a)
    if e is not None:
        s=[f['location']['end']['value'] for f in e.get('features',[]) if f['type']=='Signal']
        sp_up=s[0] if s else 0
    sp_he,cf = pred_sp(v['seq'])
    PC.append(dict(chain_id=f"psal_{a}", acc=a, clase=v['clase'], producto=v['product'], L=v['L'],
                   sp_uniprot=sp_up, up_acc=(e['primaryAccession'] if e is not None else None),
                   sp_heuristico=sp_he, sp_conf=cf,
                   sp_referencia=(sp_up if sp_up else (sp_he or 0)),
                   sp_fuente=('uniprot' if sp_up else ('heuristico' if sp_he else 'ninguno')),
                   seq=v['seq']))
pc=pd.DataFrame(PC)
print(len(pc), "cadenas del patogeno")
print(pc['sp_fuente'].value_counts().to_string())
print("largo:", pc['L'].min(), int(pc['L'].median()), pc['L'].max())

nc=pd.DataFrame([dict(chain_id=k, acc=v['acc'], tipo=v['tipo'], producto=v['desc'], L=len(v['seq']), seq=v['seq']) for k,v in NEG.items()])
print(len(nc), "senuelos")

# pares
pares=[]
for _,h in hc.iterrows():
    for _,p in pc.iterrows():
        pares.append((f"{h['chain_id']}__{p['chain_id']}", h['chain_id'], p['chain_id'], 'tamizaje', h['L_frag']+p['L']))
for _,h in hc.iterrows():
    for _,n in nc.iterrows():
        pares.append((f"{h['chain_id']}__{n['chain_id']}", h['chain_id'], n['chain_id'], 'negativo', h['L_frag']+n['L']))
pr=pd.DataFrame(pares, columns=['pair_id','chain_a','chain_b','conjunto','tokens'])
print(pr['conjunto'].value_counts().to_string())
print("tokens: min %d, mediana %d, max %d; pares >1200 tokens: %d" % (pr.tokens.min(), pr.tokens.median(), pr.tokens.max(), (pr.tokens>1200).sum()))

# ── cell 31 · run_tprsjgh04x4j2zcw0rbb4qbce1 · succeeded ────────────────────────────────────────────
import tarfile, io, shutil, textwrap
OUT=os.path.join(W,"cofolding_cluster")
for sub in ["secuencias","tablas","scripts","yaml_ejemplos"]:
    os.makedirs(os.path.join(OUT,sub), exist_ok=True)

def wfasta(path, rows, idcol, seqcol, descf):
    with open(path,"w") as f:
        for _,r in rows.iterrows():
            f.write(f">{r[idcol]} {descf(r)}\n")
            s=r[seqcol]
            for i in range(0,len(s),60): f.write(s[i:i+60]+"\n")

wfasta(os.path.join(OUT,"secuencias","host_chains.faa"), hc, 'chain_id','seq',
       lambda r: f'gen={r["gen"]} acc={r["acc"]} rango={r["frag_ini"]}-{r["frag_fin"]} L={r["L_frag"]} topologia="{r["topologia"]}" dominios="{r["dominios"]}"')
wfasta(os.path.join(OUT,"secuencias","psal_chains_full.faa"), pc, 'chain_id','seq',
       lambda r: f'acc={r["acc"]} clase={r["clase"]} L={r["L"]} sp_ref={r["sp_referencia"]} sp_fuente={r["sp_fuente"]} product="{r["producto"]}"')
wfasta(os.path.join(OUT,"secuencias","negativos.faa"), nc, 'chain_id','seq',
       lambda r: f'acc={r["acc"]} tipo={r["tipo"]} L={r["L"]} desc="{r["producto"]}"')

hc.drop(columns=['seq']).to_csv(os.path.join(OUT,"tablas","host_chains.csv"), index=False)
pc.drop(columns=['seq']).to_csv(os.path.join(OUT,"tablas","psal_chains.csv"), index=False)
nc.drop(columns=['seq']).to_csv(os.path.join(OUT,"tablas","negativos.csv"), index=False)
pr.to_csv(os.path.join(OUT,"tablas","pares.tsv"), sep="\t", index=False)
print({f: os.path.getsize(os.path.join(OUT,d,f)) for d in ['secuencias','tablas'] for f in os.listdir(os.path.join(OUT,d))})

# ── cell 32 · run_9akk5490p6yc4j8se3y7z9zj2a · succeeded ────────────────────────────────────────────
S=os.path.join(OUT,"scripts")

open(os.path.join(S,"00_msa.sh"),"w").write(r'''#!/usr/bin/env bash
# Paso 0: un MSA por PROTEINA (no por par). 235 cadenas unicas en total.
# Salida: msa/<chain_id>.a3m
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p msa logs

cat secuencias/host_chains.faa secuencias/psal_chains.faa secuencias/negativos.faa > msa/todas.faa
N=$(grep -c '^>' msa/todas.faa)
echo "Cadenas unicas a alinear: $N"

if command -v colabfold_search >/dev/null 2>&1 && [ -n "${COLABFOLD_DB:-}" ]; then
  # --- Via A: bases de datos locales de ColabFold (lo preferible en un cluster)
  echo "Via A: colabfold_search contra \$COLABFOLD_DB"
  colabfold_search --threads "${SLURM_CPUS_PER_TASK:-16}" \
      --db1 uniref30_2302_db --db3 colabfold_envdb_202108_db \
      --use-env 1 --use-templates 0 \
      msa/todas.faa "$COLABFOLD_DB" msa/raw
  # colabfold_search nombra los a3m por indice (0.a3m, 1.a3m...); renombrar al chain_id
  python3 scripts/_renombrar_a3m.py msa/todas.faa msa/raw msa
else
  # --- Via B: servidor publico MMseqs2 de ColabFold (requiere salida a internet)
  echo "Via B: api.colabfold.com (una consulta por cadena, con espera)"
  python3 scripts/00b_msa_api.py msa/todas.faa msa
fi

echo "a3m generados: $(ls msa/*.a3m 2>/dev/null | wc -l) de $N"
''')

open(os.path.join(S,"00b_msa_api.py"),"w").write(r'''#!/usr/bin/env python3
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
''')

open(os.path.join(S,"_renombrar_a3m.py"),"w").write(r'''#!/usr/bin/env python3
"""colabfold_search nombra los a3m por indice; aqui se renombran al chain_id del FASTA."""
import sys, os, shutil
fa, src, dst = sys.argv[1], sys.argv[2], sys.argv[3]
nombres=[l[1:].split()[0] for l in open(fa) if l.startswith(">")]
os.makedirs(dst, exist_ok=True)
for i,n in enumerate(nombres):
    p=os.path.join(src, f"{i}.a3m")
    if os.path.exists(p): shutil.copy(p, os.path.join(dst, f"{n}.a3m"))
    else: print("falta", n)
''')
print("ok", os.listdir(S))

# ── cell 33 · run_scvcrb42hn072vzkmkjafrf8s3 · succeeded ────────────────────────────────────────────
open(os.path.join(S,"01_recortar_sp.py"),"w").write(r'''#!/usr/bin/env python3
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
''')

open(os.path.join(S,"02_make_yaml.py"),"w").write(r'''#!/usr/bin/env python3
"""Paso 2: un YAML de Boltz por par, con los MSA precalculados por proteina.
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
''')
print("ok")

# ── cell 34 · run_e7gkejde0npdddt5ha33ay1c9y · succeeded ────────────────────────────────────────────
os.rename(os.path.join(S,"00_msa.sh"), os.path.join(S,"02_msa.sh"))
os.rename(os.path.join(S,"00b_msa_api.py"), os.path.join(S,"02b_msa_api.py"))
txt=open(os.path.join(S,"02_msa.sh")).read().replace("scripts/00b_msa_api.py","scripts/02b_msa_api.py").replace("# Paso 0:","# Paso 2:")
open(os.path.join(S,"02_msa.sh"),"w").write(txt)
os.rename(os.path.join(S,"02_make_yaml.py"), os.path.join(S,"03_make_yaml.py"))
t2=open(os.path.join(S,"03_make_yaml.py")).read().replace("Paso 2:","Paso 3:").replace("scripts/01_recortar_sp.py","scripts/01_recortar_sp.py")
open(os.path.join(S,"03_make_yaml.py"),"w").write(t2)

open(os.path.join(S,"04_boltz_array.sbatch"),"w").write(r'''#!/usr/bin/env bash
#SBATCH --job-name=boltz-psal
#SBATCH --account=CAMBIAR_CUENTA
#SBATCH --partition=CAMBIAR_PARTICION_GPU
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --array=1-6666%20
#SBATCH --output=logs/boltz_%A_%a.out
#SBATCH --error=logs/boltz_%A_%a.err
#
# PLANTILLA GENERICA DE SLURM. Ajustar account, partition, --gpus, --mem,
# --time y el %N de concurrencia a la politica del cluster antes de enviar.
# %20 limita a 20 tareas simultaneas; subirlo si la cola lo permite.
#
# Cada tarea del array hace UN par. Con 6.666 pares y ~100 s por par en una
# A100, 20 tareas en paralelo terminan en unas 9-10 h de reloj.
# Para agrupar varios pares por tarea, usar PARES_POR_TAREA (abajo) y bajar
# el rango del array a ceil(6666/PARES_POR_TAREA).

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")/..}"
mkdir -p logs resultados

PARES_POR_TAREA=${PARES_POR_TAREA:-1}
SEMILLAS=${SEMILLAS:-1}                  # 1 para el tamizaje, 3 para confirmar
MUESTRAS=${MUESTRAS:-1}                  # --diffusion_samples
PASOS=${PASOS:-200}                      # --sampling_steps

# ---- entorno: elegir UNA de las dos vias y borrar la otra -------------------
# (a) modulo del cluster
# module load cuda/12.4 boltz/2.1
# (b) entorno propio (ver README)
if [ -f "$HOME/venv-boltz/bin/activate" ]; then source "$HOME/venv-boltz/bin/activate"; fi
# -----------------------------------------------------------------------------

export BOLTZ_CACHE="${BOLTZ_CACHE:-$HOME/.boltz}"   # pesos del modelo, compartidos

PARES=tablas/pares.tsv
I=${SLURM_ARRAY_TASK_ID:-1}
INI=$(( (I-1)*PARES_POR_TAREA + 1 ))
FIN=$(( I*PARES_POR_TAREA ))

for n in $(seq "$INI" "$FIN"); do
  LINEA=$(( n + 1 ))                      # +1 por la cabecera
  read -r PAIR CA CB CONJ TOK < <(awk -v l="$LINEA" 'NR==l{print $1,$2,$3,$4,$5}' "$PARES")
  [ -z "${PAIR:-}" ] && continue
  Y="yaml/$CONJ/$PAIR.yaml"
  if [ ! -f "$Y" ]; then python3 scripts/03_make_yaml.py "$n" "$n"; fi
  D="resultados/$CONJ/$PAIR"
  if [ -s "$D/predictions/$PAIR/confidence_${PAIR}_model_0.json" ]; then
    echo "ya hecho: $PAIR"; continue
  fi
  mkdir -p "$D"
  echo "== $PAIR  ($CA + $CB, $TOK tokens)"
  srun --ntasks=1 boltz predict "$Y" \
      --out_dir "$D" \
      --cache "$BOLTZ_CACHE" \
      --diffusion_samples "$MUESTRAS" \
      --sampling_steps "$PASOS" \
      --seed "$((n % 1000))" \
      --output_format mmcif \
      --num_workers "${SLURM_CPUS_PER_TASK:-8}" \
      --accelerator gpu
done
''')

open(os.path.join(S,"05_recolectar.py"),"w").write(r'''#!/usr/bin/env python3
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
''')
for f in sorted(os.listdir(S)): print(f, os.path.getsize(os.path.join(S,f)))

# ── cell 35 · run_s7mwxnk0a5r442x5hxa6zg3ap0 · succeeded ────────────────────────────────────────────
import random
random.seed(7)
seqs_all = {**{r['chain_id']: r['seq'] for _,r in hc.iterrows()},
            **{r['chain_id']: r['seq'][int(r['sp_referencia'] or 0):] for _,r in pc.iterrows()},
            **{r['chain_id']: r['seq'] for _,r in nc.iterrows()}}
ej = pr[pr.conjunto=='tamizaje'].sample(7, random_state=7).to_dict('records') + \
     pr[pr.conjunto=='negativo'].sample(3, random_state=7).to_dict('records')
YD=os.path.join(OUT,"yaml_ejemplos")
for p in ej:
    lines=["version: 1","sequences:"]
    for letra,cid in (("A",p['chain_a']),("B",p['chain_b'])):
        msa="empty" if cid.startswith("neg_shuf_") else f"../msa/{cid}.a3m"
        lines += ["  - protein:", f"      id: {letra}", f"      sequence: {seqs_all[cid]}", f"      msa: {msa}"]
    open(os.path.join(YD, p['pair_id']+".yaml"),"w").write("\n".join(lines)+"\n")
print(sorted(os.listdir(YD)))
print(open(os.path.join(YD, ej[0]['pair_id']+".yaml")).read()[:400])

# ── cell 36 · run_05a43vxzty80qq958gfjtcghaq · succeeded ────────────────────────────────────────────
readme = f"""# Co-folding *Salmo salar* x *Piscirickettsia salmonis* — paquete de entrada para clúster

Generado el 2026-12-29. Pensado para que alguien que no conoce el proyecto pueda
correrlo de principio a fin. Todo lo que hay que editar está marcado con
`CAMBIAR_` en `scripts/04_boltz_array.sbatch`.

## 1. Qué es esto

Tamizaje de interacción proteína–proteína por co-plegamiento (Boltz) entre:

* **Lado hospedador**: {len(hc)} cadenas derivadas de 23 receptores de salmón del Atlántico
  (*Salmo salar*) seleccionados por expresión en riñón cefálico durante infección
  por *P. salmonis*. 12 vienen de un panel curado de receptores inmunes y de
  adhesión; 11 se encontraron en el transcriptoma fuera de ese panel.
* **Lado patógeno**: {len(pc)} proteínas de superficie de *P. salmonis* presentes en ≥95 % de
  los genomas de los dos genogrupos chilenos (LF-89 y EM-90). Son los
  representantes de clúster del pangenoma de 93 ensambles RefSeq, clasificados
  como superficie con TMbed (OMP = barril de membrana externa,
  SEC = secretada/periplásmica, MPS = membrana con péptido señal).
* **Señuelos negativos**: {len(nc)} proteínas para construir la distribución nula de
  ipTM/PAE, sin la cual los valores de ipTM del tamizaje no se pueden interpretar.

Total: **{len(pr)} predicciones** ({(pr.conjunto=='tamizaje').sum()} de tamizaje + {(pr.conjunto=='negativo').sum()} negativas),
sobre **{len(hc)+len(pc)+len(nc)} cadenas únicas**.

## 2. Las dos decisiones de diseño que condicionan los archivos

**(a) Un MSA por proteína, no por par.** Calcular el MSA por par significaría
{len(pr)*2} búsquedas; por proteína son {len(hc)+len(pc)+len(nc)}. Los YAML de Boltz apuntan a
`msa/<chain_id>.a3m`, que se genera una sola vez (paso 2). Esto es lo que hace
que el tamizaje sea viable: la búsqueda de MSA es más cara que el plegamiento.

**(b) Recorte a dominios extracelulares.** Un receptor de membrana completo
mete en el modelo la cola citoplasmática y la hélice transmembrana, que no
participan en el contacto y consumen tokens. Cada receptor se recortó a su
ectodominio según la topología anotada:

| topología | qué se conserva |
|---|---|
| secretada / sin TM | la proteína madura (sin péptido señal) |
| tipo I (TM C-terminal) | desde el final del péptido señal hasta antes de la TM |
| tipo II (N-term citoplásmico) | desde el final de la TM hasta el C-terminal |
| politópica (≥3 TM) | **no se recorta** (ver `c3ar1` abajo) |

Los ectodominios de más de 700 aa se partieron en fragmentos guiados por los
dominios anotados, con 20 aa de solape, para que ningún par pase de ~2.000
tokens. Así `stab1` (2.572 aa) y `stab2` (2.547 aa) quedan en 4 fragmentos cada
uno, y las tres integrinas alfa en 2 (cabeza = hélice beta FG-GAP + dominio
VWA/I, donde se une el ligando; y la región tallo/pantorrilla). La columna
`dominios` de `tablas/host_chains.csv` dice qué dominios cayeron en cada
fragmento.

Tamaño de los pares: mediana {int(pr.tokens.median())} tokens, máximo {int(pr.tokens.max())},
{int((pr.tokens>1200).sum())} pares por encima de 1.200. Con eso, 40 GB de VRAM alcanzan; si la GPU
tiene menos, filtrar `tablas/pares.tsv` por la columna `tokens`.

## 3. Orden de ejecución

```bash
python3 scripts/01_recortar_sp.py        # péptido señal del patógeno -> secuencias/psal_chains.faa
bash    scripts/02_msa.sh                # un .a3m por cadena  (el paso más largo)
python3 scripts/03_make_yaml.py          # un YAML por par (también lo hace el array si falta)
sbatch  scripts/04_boltz_array.sbatch    # EDITAR ANTES: account, partition, GPU, tiempo
python3 scripts/05_recolectar.py         # tabla de resultados + umbral de ipTM desde el nulo
```

Los pasos 1, 3 y 5 son CPU y segundos. El paso 2 es el cuello de botella.
El paso 4 es reanudable: salta los pares que ya tienen
`confidence_<pair>_model_0.json`, así que se puede relanzar sin perder trabajo.

## 4. Requisitos del entorno

**Boltz.** Sirve Boltz-1 o Boltz-2; el paquete se probó contra la interfaz de
línea de comandos de Boltz-2 (`boltz predict <yaml>`). Si no está instalado:

```bash
python3 -m venv ~/venv-boltz && source ~/venv-boltz/bin/activate
pip install --upgrade pip
pip install boltz            # para Boltz-2:  pip install "boltz[cuda]"
export BOLTZ_CACHE=$HOME/.boltz    # ~3 GB de pesos, se bajan en la primera corrida
boltz predict yaml_ejemplos/host_c1qa__psal_WP_032126730.1.yaml --out_dir /tmp/prueba
```

Requiere Python ≥3.10, CUDA ≥11.8 y PyTorch con GPU. Los pesos se descargan de
internet la primera vez: si los nodos de cómputo no tienen salida, bajarlos
desde un nodo de login y fijar `BOLTZ_CACHE` a una ruta compartida.

**MSA.** Dos vías, `scripts/02_msa.sh` elige sola:

* *Vía A, preferible*: `colabfold_search` con las bases locales de ColabFold
  (UniRef30 + ColabFoldDB, ~1 TB). Exportar `COLABFOLD_DB` apuntando a ellas.
* *Vía B*: el servidor público `api.colabfold.com`, una consulta por cadena con
  espera entre consultas. {len(hc)+len(pc)+len(nc)} consultas tardan unas 2–4 h y necesitan salida a
  internet desde el nodo donde corra. Es un servicio compartido: no paralelizar.

**SignalP 6 (opcional pero recomendado).** Ver la sección 6.

**Disco.** Los MSA pesan ~2–5 GB. Las estructuras, ~0,5–2 MB por par en mmCIF:
contar **10–15 GB** para los {len(pr)} pares. Los YAML son ~15 MB.

## 5. Cómo se interpreta el resultado

`scripts/05_recolectar.py` arma `resultados_cofolding.csv` con ipTM, pTM, pLDDT
del complejo y el iPDE por par, y calcula los percentiles de ipTM sobre los
{(pr.conjunto=='negativo').sum()} pares negativos. **El umbral se toma de ahí, no de un valor de
la literatura**: ipTM es sensible al largo, a la profundidad del MSA y al
organismo, así que un corte fijo (0,5, 0,6) no es comparable entre tamizajes.
El criterio sugerido es el percentil 99 del nulo.

Los negativos son de tres tipos, y cada uno controla algo distinto:

* `citoplasmica_P.salmonis` (10): proteínas del mismo proteoma pero del
  compartimento equivocado (ribosomales, cinasas, DHFR). Controla el sesgo de
  "proteínas del mismo organismo tienden a dar ipTM alto".
* `superficie_B.subtilis` (5): proteínas de superficie de un organismo no
  relacionado y no patógeno de peces. Controla "superficie contra superficie".
* `permutada` (6): proteínas de superficie reales de *P. salmonis* con la
  secuencia barajada, misma composición y mismo largo. Controla largo y
  composición. Van con `msa: empty` porque una secuencia permutada no tiene
  homólogos; eso las hace un nulo más duro, no más blando.

Cada señuelo se cruza con las {len(hc)} cadenas del hospedador, de modo que el nulo
es específico de cada receptor y no uno global.

## 6. Limitaciones que hay que tener presentes

**Péptido señal del patógeno: sin resolver del todo.** Las {len(pc)} proteínas de
*P. salmonis* se entregan **completas** en `secuencias/psal_chains_full.faa`.
Solo {int((pc.sp_fuente=='uniprot').sum())} tienen sitio de corte anotado en UniProt; para el resto la columna
`sp_referencia` de `tablas/psal_chains.csv` trae una heurística tipo von Heijne
que, contra las {int((pc.sp_fuente=='uniprot').sum())} anotadas, acierta dentro de ±2 aa en 13 de 22 casos y
dentro de ±5 aa en 19 de 22. **Eso no alcanza para fijar un sitio de corte.**
Si SignalP 6 está disponible en el clúster, `scripts/01_recortar_sp.py` lo usa
automáticamente y ese es el camino correcto. Si no, usa la tabla y lo deja
anotado en la cabecera de cada secuencia (`metodo_sp=`). La opción
`--sin-recorte` deja las secuencias completas, que es la alternativa honesta:
Boltz modela el péptido señal como una hélice suelta, lo que cuesta tokens pero
no inventa recorte.

**Los 11 candidatos nuevos no están curados a mano.** Vienen de anotación
automática de RefSeq sobre el transcriptoma, no de curación manual. Dos ya
cambiaron de nombre respecto de la tabla de origen: `LOC123732929` figura hoy
como *CD5 antigen-like* (no "scavenger receptor cysteine-rich type 1") y
`LOC106567480` como *T-cell immunoglobulin and mucin domain-containing protein
4-like*. Ambas asignaciones son coherentes en familia, pero conviene revisarlas
antes de leer un resultado positivo como biología.

**`LOC106596487` es un modelo retirado.** Era el candidato más expresado del
conjunto (4.528 TPM en peces moribundos), pero NCBI dio de baja el gen
("DISCONTINUED: this record has been withdrawn... represented a gene that is
not currently annotated"). La secuencia que va en el paquete es el ORF más
largo traducido de la región genómica (NC_059448.1:57.137.140-57.138.141,
182 aa, un exón). Tiene el motivo globular C1q claro pero **no tiene péptido
señal**, lo que para un C1q secretado es raro y es probablemente la razón por
la que el modelo se retiró. Hay dos parálogos vivos de la misma familia en el
conjunto (`LOC106563105`, `LOC106598732`). Si se quiere un conjunto limpio,
sacar esta cadena.

**`c3ar1` no se recorta.** Es un receptor acoplado a proteína G de 7 hélices
transmembrana: no tiene "ectodominio" en el sentido de los demás. Va completo
(364 aa). Un ipTM alto contra este receptor hay que mirarlo con cuidado,
porque el contacto podría caer en la cara intracelular, que es un artefacto.
Revisar con qué residuos contacta antes de darlo por bueno.

**Topología predicha en 3 de 23 receptores.** `LOC106567480`, `LOC100136447` y
`LOC106596487` no tienen entrada en UniProt con secuencia idéntica, así que su
péptido señal y su hélice transmembrana se predijeron con un barrido de
hidrofobicidad (Kyte-Doolittle, ventana de 21). La columna
`fuente_topologia` de `tablas/host_chains.csv` lo marca.

**Una sola semilla en el tamizaje.** El `sbatch` corre con
`--diffusion_samples 1`. Es lo correcto para tamizar, pero cualquier candidato
que pase el umbral hay que volver a correrlo con 3 semillas y la proteína
entera antes de creerle. La variable `MUESTRAS` del `sbatch` lo cambia.

## 7. Contenido del paquete

```
secuencias/
  host_chains.faa        {len(hc)} cadenas del hospedador, ya recortadas
  psal_chains_full.faa   {len(pc)} proteínas de superficie de P. salmonis, completas
  psal_chains.faa        <- lo crea scripts/01_recortar_sp.py
  negativos.faa          {len(nc)} señuelos
tablas/
  host_chains.csv        procedencia, topología, coordenadas del fragmento, dominios
  psal_chains.csv        clase TMbed, producto, sitio de corte de referencia y su fuente
  negativos.csv          tipo de control de cada señuelo
  pares.tsv              {len(pr)} pares: pair_id, chain_a, chain_b, conjunto, tokens
scripts/                 01 a 05, en orden de ejecución
yaml_ejemplos/           10 YAML ya armados, para ver el formato y probar la instalación
```

Las cabeceras de los FASTA llevan la procedencia de cada secuencia: accesión
de RefSeq o UniProt, rango del fragmento sobre la proteína completa, largo y
topología.

## 8. Contacto

Proyecto de Cristian Gallardo, Universidad de Concepción.
"""
open(os.path.join(OUT,"README.md"),"w").write(readme)
print(len(readme), "caracteres")

# ── cell 37 · run_39w099h4e1h20113wkkptsk36m · succeeded ────────────────────────────────────────────
p4=os.path.join(S,"04_boltz_array.sbatch")
t=open(p4).read()
t=t.replace('SEMILLAS=${SEMILLAS:-1}                  # 1 para el tamizaje, 3 para confirmar\n','')
t=t.replace('''  if [ -s "$D/predictions/$PAIR/confidence_${PAIR}_model_0.json" ]; then
    echo "ya hecho: $PAIR"; continue
  fi''','''  # boltz escribe en $D/boltz_results_<nombre>/predictions/<nombre>/
  if compgen -G "$D/*/predictions/*/confidence_*_model_0.json" > /dev/null; then
    echo "ya hecho: $PAIR"; continue
  fi''')
open(p4,"w").write(t)

# comprobar que los YAML de ejemplo parsean y que las secuencias cuadran
import yaml as _y
ok=0
for f in sorted(os.listdir(os.path.join(OUT,"yaml_ejemplos"))):
    d=_y.safe_load(open(os.path.join(OUT,"yaml_ejemplos",f)))
    assert d['version']==1 and len(d['sequences'])==2
    for e in d['sequences']:
        pr_=e['protein']; assert set(pr_)=={'id','sequence','msa'}
        assert all(c in 'ACDEFGHIKLMNPQRSTVWYXBZUO' for c in pr_['sequence']), (f, set(pr_['sequence']))
    ok+=1
print(ok, "YAML de ejemplo validos")

# copiar al directorio del proyecto
DST="/mnt/project-files/paso3/cofolding_cluster"
if os.path.exists(DST): shutil.rmtree(DST)
shutil.copytree(OUT, DST)
# zip para transferir al cluster de una sola vez
zp=shutil.make_archive("/mnt/project-files/paso3/cofolding_cluster_paquete", "zip", root_dir="/mnt/project-files/paso3", base_dir="cofolding_cluster")
print(zp, os.path.getsize(zp))
for root,dirs,files in os.walk(DST):
    for f in sorted(files): print(os.path.relpath(os.path.join(root,f), DST), os.path.getsize(os.path.join(root,f)))

