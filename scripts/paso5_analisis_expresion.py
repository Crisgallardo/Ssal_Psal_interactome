#!/usr/bin/env python3
# Claude Science — the python cells of one conversation, exported 2026-12-29 15:33 UTC
# assembled by Claude Science from its record of each cell (the cell's code as read back after it ran) — the code that RAN, nothing re-derived but for ACCOUNT-ID-REMOVED, which stands for an account's folder in a path, and for a cell marked kept, which stands indented inside try/except and ends with the statement that failed; run it top to bottom in one interpreter

# ── cell 1 · run_6f1b1270p8a9492mcfwy0ecpa6 · succeeded ─────────────────────────────────────────────
import pandas as pd, numpy as np, glob, os
up='/mnt/user-data/uploads'
files={os.path.basename(p):p for p in glob.glob(up+'/*.csv')}
D={}
for k,p in sorted(files.items()):
    tag=('tier0' if 'tier0' in k else 'rec216')+'_'+('coh' if 'cohabitacion' in k else 'cds')
    D[tag]=pd.read_csv(p)
cur=pd.read_csv('/mnt/project-files/paso2/receptores_curados.csv')
t0=pd.read_csv('/mnt/project-files/paso2/receptores_tier0.csv')
ann=cur.set_index('Entry'); tier0_set=set(t0.Entry)
def mat(d,kind='Total counts'):
    s=[c.split(' (GE)')[0] for c in d.columns if c.endswith('- '+kind)]
    m=d.set_index('Name')[[f'{x} (GE) - {kind}' for x in s]]; m.columns=s; return m
cnt1=mat(D['rec216_cds']); tpm1=mat(D['rec216_cds'],'TPM')
cnt2=mat(D['rec216_coh']); tpm2=mat(D['rec216_coh'],'TPM')
for m in (cnt1,tpm1): m.columns=[c.replace('RNA_','') for c in m.columns]
for m in (cnt2,tpm2): m.columns=[c.replace('Hk_','HK_') for c in m.columns]
def sizefac(c):
    lg=np.log(c.replace(0,np.nan)); return np.exp((lg.sub(lg.mean(axis=1),axis=0)).median(axis=0,skipna=True))
norm_exp1=cnt1.div(sizefac(cnt1),axis=1); norm_exp2=cnt2.div(sizefac(cnt2),axis=1)
PC=5
def fc(norm,ctrl,conds,minc=20):
    sub=norm[[ctrl]+conds]; expr=sub.max(axis=1)>=minc
    o=pd.DataFrame(index=norm.index)
    for c in conds: o[c]=np.log2((norm[c]+PC)/(norm[ctrl]+PC))
    return o.where(expr,np.nan)
LFC=pd.concat([fc(norm_exp1,'HK_Ctrl',['HK_A','HK_B','HK_AB']),
               fc(norm_exp1,'Gill_Ctrl',['Gill_A','Gill_B','Gill_AB']),
               fc(norm_exp2,'HK_T0_Ctrl',['HK_T_LF89','HK_T_EM90','HK_Ch_LF89','HK_Ch_EM90'])],axis=1)
num=list(LFC.columns)
master=LFC.copy()
master.insert(0,'tier0',[i in tier0_set for i in master.index])
master.insert(0,'familia',ann.reindex(master.index)['familia'])
master.insert(0,'proteina',ann.reindex(master.index)['proteina'])
master.insert(0,'gen',ann.reindex(master.index)['gen'])
master.index.name='uniprot'
ab=pd.concat([tpm1['HK_Ctrl'],tpm2['HK_T0_Ctrl']],axis=1).mean(axis=1)
print(master.shape, master[num].notna().any(axis=1).sum())

# A = EM-90, B = LF-89 -> cruce entre experimentos por genogrupo
g=pd.DataFrame({'exp1_EM90':master['HK_A'],'exp1_LF89':master['HK_B'],
                'exp2_EM90':master[['HK_T_EM90','HK_Ch_EM90']].mean(axis=1),
                'exp2_LF89':master[['HK_T_LF89','HK_Ch_LF89']].mean(axis=1)})
from scipy import stats
for a,b,lab in [('exp1_EM90','exp2_EM90','EM-90 exp.1 vs exp.2'),
                ('exp1_LF89','exp2_LF89','LF-89 exp.1 vs exp.2'),
                ('exp1_EM90','exp2_LF89','EM-90 exp.1 vs LF-89 exp.2'),
                ('exp1_LF89','exp2_EM90','LF-89 exp.1 vs EM-90 exp.2')]:
    s=g[[a,b]].dropna(); r=stats.pearsonr(s[a],s[b])
    print(f'{lab}: n={len(s)} r={r[0]:.2f} p={r[1]:.1e}')

# ── cell 2 · run_wrg2aaya3w0m5mfshnfb5ccfd0 · succeeded ─────────────────────────────────────────────
import os, matplotlib
try:
    exec(open(os.environ["CS_PLUGINS"]+"/claude-science/skills/sci-core-figure-style/kernel.py","rb").read())
except (KeyError,OSError): print("figure helpers not loaded")
matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib as mpl
from matplotlib.colors import TwoSlopeNorm
os.makedirs('resultados_expresion',exist_ok=True)

COLS=num
BLOCKS=[('Riñón cefálico\nexp. 1',['HK_A','HK_B','HK_AB']),('Branquia\nexp. 1',['Gill_A','Gill_B','Gill_AB']),
        ('Riñón cefálico\nexp. 2 (cohabitación)',['HK_T_LF89','HK_T_EM90','HK_Ch_LF89','HK_Ch_EM90'])]
PRETTY={'HK_A':'EM-90','HK_B':'LF-89','HK_AB':'mezcla','Gill_A':'EM-90','Gill_B':'LF-89','Gill_AB':'mezcla',
        'HK_T_LF89':'T LF-89','HK_T_EM90':'T EM-90','HK_Ch_LF89':'CH LF-89','HK_Ch_EM90':'CH EM-90'}
FAMAB={'MHC clase I':'MHC-I','MHC clase I;MHC clase II':'MHC-I/II','MHC clase II':'MHC-II','TLR':'TLR',
 'cadherina':'Cadh','complemento (receptor/componente)':'Compl','integrina':'Integ','lectina tipo C':'Lec-C',
 'lectina tipo I / siglec':'Siglec','mucina / glicoproteina de superficie':'Mucina',
 'receptor de quimioquina/citoquina':'Citoq','receptor scavenger':'Scav','transferrina / hierro':'TfR'}

def heat(df,path,title,figh):
    apply_figure_style(sizes=(9,8,7))
    d=df.sort_values(['familia','gen'])
    M=d[COLS].to_numpy(dtype=float)
    lab=[f"{(g if isinstance(g,str) else u)}  ·  {FAMAB[f]}" for u,g,f in zip(d.index,d['gen'],d['familia'])]
    fig,ax=plt.subplots(figsize=(7.2,figh),layout='constrained')
    vmax=min(np.nanmax(np.abs(M)),5)
    cmap=mpl.colormaps['RdBu_r'].copy(); cmap.set_bad('#E6E6E6')
    im=ax.pcolormesh(np.ma.masked_invalid(M),cmap=cmap,norm=TwoSlopeNorm(0,-vmax,vmax),
                     edgecolors='white',linewidth=0.4)
    ax.set_yticks(np.arange(len(lab))+.5); ax.set_yticklabels(lab)
    ax.set_xticks(np.arange(len(COLS))+.5); ax.set_xticklabels([PRETTY[c] for c in COLS],rotation=45,ha='right')
    ax.invert_yaxis(); ax.set_frame_on(False); ax.tick_params(length=0)
    x=0
    for name,cs in BLOCKS:
        ax.text(x+len(cs)/2,-0.4,name,ha='center',va='bottom',fontsize=8); x+=len(cs)
        if x<len(COLS): ax.axvline(x,color='black',lw=1.2)
    fams=d['familia'].to_numpy(); start=0
    for i in range(1,len(fams)+1):
        if i==len(fams) or fams[i]!=fams[start]:
            ax.plot([-0.15,-0.15],[start+0.12,i-0.12],color='#6B6B6B',lw=2,clip_on=False); start=i
    cb=fig.colorbar(im,ax=ax,shrink=0.3,aspect=12,pad=0.02)
    cb.set_label('log$_2$ del cambio frente al control\n(gris: no expresado)',fontsize=8)
    fig.suptitle(title,x=0.01,ha='left',fontsize=9)
    fig.savefig(path); print(check_figure(fig,path,final_width_in=7.2,min_pt=7)); plt.close(fig)

# Shows: tier0.png: Panel tier-0: mapa de calor del log2 del cambio frente al control para 31 receptores (eje y, con su familia) en diez condiciones (eje x: EM-90, LF-89 y mezcla en riñón cefálico y branquia del experimento 1; troyanos y cohabitantes de LF-89 y EM-90 en el de cohabitación). C3 (LOC106595495) sube en los dos experimentos (log2FC 1,06 a 3,81) y c3ar1 solo en cohabitación (1,33 a 4,31).
# Methods: tier0.png
# 1. Se parte de los conteos de CLC del panel de 216 receptores; las tablas de 32 no se usan porque el mapeo compitió contra una referencia distinta.
# 2. Conteos normalizados con factores de tamaño por mediana de razones, calculados dentro del panel.
# 3. log2FC = log2((conteo normalizado + 5) / (conteo del control + 5)), con el control propio de cada tejido y experimento.
# 4. Un receptor se marca no expresado (gris) si su conteo normalizado máximo en ese contraste no llega a 20.
# 5. Filas: los 31 receptores del panel tier-0 presentes en la tabla, ordenados por familia.
# Changed: las columnas del experimento 1 pasan de A, B y A+B a EM-90, LF-89 y mezcla, según la correspondencia que dio el usuario.
heat(master[master.tier0],'resultados_expresion/tier0.png','Panel tier-0: respuesta de los receptores a la infección',6.6)

# Shows: top_respuesta.png: Receptores con mayor respuesta: mapa de calor del log2 del cambio frente al control para los 50 receptores con |log2FC| de 2 o más en alguna condición (eje y, con su familia), en diez condiciones (eje x). El riñón cefálico del experimento 1 concentra los cambios y la branquia casi no responde.
# Methods: top_respuesta.png
# 1. Se parte de los conteos de CLC del panel de 216 receptores; las tablas de 32 no se usan porque el mapeo compitió contra una referencia distinta.
# 2. Conteos normalizados con factores de tamaño por mediana de razones, calculados dentro del panel.
# 3. log2FC = log2((conteo normalizado + 5) / (conteo del control + 5)), con el control propio de cada tejido y experimento.
# 4. Un receptor se marca no expresado (gris) si su conteo normalizado máximo en ese contraste no llega a 20.
# 5. Filas: los 50 receptores con |log2FC| de 2 o más en al menos una de las diez condiciones, ordenados por familia.
# Changed: las columnas del experimento 1 pasan de A, B y A+B a EM-90, LF-89 y mezcla.
heat(master[(master[num].abs()>=2).any(axis=1)],'resultados_expresion/top_respuesta.png',
     'Receptores con mayor respuesta a la infección (|log$_2$FC| ≥ 2)',9.8)

# ── cell 3 · run_hdd2p3q4kgkbxfvc35f7jwgy7s · succeeded ─────────────────────────────────────────────
from scipy import stats
apply_figure_style(sizes=(10,9,8))
panels=[('HK_B','HK_A','Exp. 1, riñón cefálico','LF-89 (log$_2$FC)','EM-90 (log$_2$FC)'),
        ('HK_T_LF89','HK_T_EM90','Cohabitación: troyanos','LF-89 (log$_2$FC)','EM-90 (log$_2$FC)'),
        ('HK_Ch_LF89','HK_Ch_EM90','Cohabitación: cohabitantes','LF-89 (log$_2$FC)','EM-90 (log$_2$FC)')]
g=pd.DataFrame({'x':master['HK_A'],'y':master[['HK_T_EM90','HK_Ch_EM90']].mean(axis=1),'tier0':master.tier0})
st=[]
for x,y,_,_,_ in panels:
    s=master[[x,y]].dropna(); r=stats.pearsonr(s[x],s[y]); st.append((len(s),r[0]))
    print(x,y,len(s),round(r[0],2))
s4=g.dropna(subset=['x','y']); r4=stats.pearsonr(s4.x,s4.y); print('cruce EM-90',len(s4),round(r4[0],2),'%.2f'%r4[1])

fig,axes=plt.subplots(2,2,figsize=(5.6,5.4),layout='constrained')
axl=axes.ravel()
def panel(ax,sx,sy,t0mask,t,xl,yl,r,n,L):
    lo=min(sx.min(),sy.min())-0.8; hi=max(sx.max(),sy.max())+0.8
    ax.plot([lo,hi],[lo,hi],color='#B0B0B0',lw=0.8,zorder=0)
    ax.axhline(0,color='#E8E8E8',lw=0.6,zorder=0); ax.axvline(0,color='#E8E8E8',lw=0.6,zorder=0)
    ax.scatter(sx[~t0mask],sy[~t0mask],s=10,facecolor='#9FB6C9',edgecolor='none',alpha=.85,label='resto del panel')
    ax.scatter(sx[t0mask],sy[t0mask],s=20,facecolor='#C1272D',edgecolor='white',linewidth=.4,marker='D',label='tier-0')
    ax.set_xlim(lo,hi); ax.set_ylim(lo,hi); ax.set_aspect('equal')
    ax.set_title(f'{t}\nr = {r:.2f}, n = {n}',loc='left',fontsize=8.5,pad=6)
    ax.set_xlabel(xl); ax.set_ylabel(yl); panel_letter(ax,L,dx=-0.3,dy=1.10)
for ax,(x,y,t,xl,yl),(n,r),L in zip(axl,panels,st,'abc'):
    s=master[[x,y,'tier0']].dropna(subset=[x,y]); panel(ax,s[x],s[y],s.tier0.to_numpy(),t,xl,yl,r,n,L)
panel(axl[3],s4.x,s4.y,s4.tier0.to_numpy(),'EM-90 en los dos experimentos',
      'Exp. 1 (log$_2$FC)','Cohabitación (log$_2$FC)',r4[0],len(s4),'d')
fig.legend(*axl[0].get_legend_handles_labels(),loc='outside lower center',ncols=2)

# Shows: genogrupos.png: Comparación de genogrupos: cuatro gráficos de dispersión del log2 del cambio frente al control en riñón cefálico, con la diagonal de igualdad y los receptores tier-0 marcados aparte. LF-89 frente a EM-90 en el experimento 1 (a, r = 0,85, n = 150), en troyanos (b, r = 0,65, n = 127) y en cohabitantes (c, r = 0,66, n = 127); y EM-90 del experimento 1 frente a EM-90 de la cohabitación (d, r = 0,13, n = 120). Los dos genogrupos se parecen mucho dentro de cada experimento y nada entre experimentos.
# Methods: genogrupos.png
# 1. Se parte de los conteos de CLC del panel de 216 receptores; las tablas de 32 no se usan porque el mapeo compitió contra una referencia distinta.
# 2. Conteos normalizados con factores de tamaño por mediana de razones, calculados dentro del panel.
# 3. log2FC = log2((conteo normalizado + 5) / (conteo del control + 5)), con el control propio de cada experimento.
# 4. En el experimento 1, A es EM-90 y B es LF-89, según la correspondencia que dio el usuario.
# 5. En el panel d, el valor de la cohabitación es la media de troyanos y cohabitantes de EM-90.
# 6. Solo entran los receptores expresados en ese contraste (conteo normalizado máximo 20 o más); r es la correlación de Pearson.
# 7. Hay un solo pez por condición, así que la dispersión incluye la variación entre individuos y no solo el efecto del genogrupo.
# Changed: los ejes del experimento 1 pasan de A y B a LF-89 y EM-90, y se añade el panel d, que compara el mismo genogrupo entre los dos experimentos.
fig.savefig('resultados_expresion/genogrupos.png')
print(check_figure(fig,'resultados_expresion/genogrupos.png',final_width_in=5.6,min_pt=7)); plt.close(fig)

# ── cell 4 · run_5sns62s6crhj3c43nv2wa3yfrp · succeeded ─────────────────────────────────────────────
ren={'HK_A':'HK_EM90','HK_B':'HK_LF89','HK_AB':'HK_mezcla',
     'Gill_A':'Gill_EM90','Gill_B':'Gill_LF89','Gill_AB':'Gill_mezcla'}
out=master.rename(columns=ren)
out.round(3).to_csv('resultados_expresion/log2FC_receptores.csv')
pri=out.copy(); pri['TPM_basal_HK']=ab.round(0)
pri['resp_exp1_HK']=pri[['HK_EM90','HK_LF89','HK_mezcla']].mean(axis=1)
pri['resp_exp2_HK']=pri[['HK_T_LF89','HK_T_EM90','HK_Ch_LF89','HK_Ch_EM90']].mean(axis=1)
pri.sort_values('TPM_basal_HK',ascending=False).round(3).to_csv('resultados_expresion/prioridad_receptores_HK.csv')
print(list(out.columns))
# valores que cita el informe, recomprobados
for u in ['A0A1S3QRL5','A0A1S3LU94','A0A1S3PUT7','A0A1S3NW76','A0ABM3EV18']:
    print(u, ann.gen.get(u), out.loc[u,[c for c in out.columns if c not in ('gen','proteina','familia','tier0')]].round(2).to_dict())

# ── cell 5 · run_1z48zfyejrs8b5rwz9fgxn3c8j · succeeded ─────────────────────────────────────────────
rep = r"""# Expresión de los receptores de *Salmo salar* durante la infección por *Piscirickettsia salmonis*

Análisis de las cuatro tablas de CLC Genomics Workbench entregadas el 29 de diciembre de 2026:
el panel de 216 receptores curados (paso 2) y su subconjunto tier-0 de 32, cuantificados en dos
experimentos independientes. En el experimento 1, **el genogrupo A es EM-90 y el B es LF-89**
(correspondencia dada por el usuario); aquí se usan siempre los nombres de genogrupo.

## 1. Qué hay en los datos

| Experimento | Tejidos | Condiciones | Muestras |
|---|---|---|---|
| 1 (inyección) | riñón cefálico, branquia | control, EM-90, LF-89, mezcla de ambos | 8 (una por tejido × condición) |
| 2 (cohabitación) | riñón cefálico | T0 control, troyanos (T) y cohabitantes (CH) de LF-89 y EM-90 | 5 |

Las tablas traen 214 de los 216 receptores (faltan `Q8HWJ0`, el MHC I UBA, y `B2XBN9`, los dos
que tampoco tenían CDS en nucleótidos) y 31 de los 32 del tier-0.

**Tres cosas condicionan todo lo que sigue y conviene tenerlas presentes:**

1. **No hay réplicas biológicas.** Hay un solo valor por condición, así que no se puede estimar
   la variación entre peces ni calcular valores p. Todo lo que sigue son cambios de magnitud
   descritos, no diferencias contrastadas estadísticamente. Un cambio de 2 veces en un solo pez
   puede ser variación individual.
2. **La normalización de CLC es interna al panel.** El TPM de cada tabla suma exactamente
   1.000.000 sobre los 214 (o 31) genes del archivo, es decir, es la composición *dentro del
   panel de receptores*, no la expresión respecto del transcriptoma. Un receptor puede "subir"
   solo porque los demás del panel bajaron. Aquí se usaron los conteos crudos renormalizados con
   factores de tamaño por mediana de razones, que es más robusto, pero sigue siendo una
   normalización interna al panel.
3. **Las tablas de 32 y de 216 no son comparables entre sí.** Para 20 de los 31 genes compartidos
   los conteos difieren entre ambos archivos (por ejemplo `LOC106582060`: 6.793 frente a 7.234
   lecturas en `RNA_HK_Ctrl`), porque el mapeo compitió contra una referencia distinta en cada
   caso. **Se usó siempre la tabla de 216**, que es la referencia más completa; el tier-0 se marca
   como una columna, no como un archivo aparte.

De los 214 receptores, 179 se expresan en al menos un contraste (conteo normalizado máximo ≥ 20)
y 35 no se detectan en ningún tejido.

## 2. El riñón cefálico responde; la branquia casi no

Con el umbral de 2 veces de cambio frente a su propio control:

| Contraste | Receptores expresados | Con \|log2FC\| > 1 |
|---|---|---|
| Riñón cefálico, exp. 1 | 150 | 80 |
| Branquia, exp. 1 | 166 | 23 |
| Riñón cefálico, exp. 2 | 127 | 66 |

La branquia expresa más receptores pero mueve muchos menos: el único cambio grande y coherente
allí es la vía lítica del complemento (C6 `C0H9G0` y `c6.2`, log2FC 3,2 y 3,1 con la mezcla; C3
`LOC106595495`, 2,5 con LF-89) y el receptor de IL-12 `il12rb2` (1,7 a 2,5 en las tres
condiciones).

![Receptores con mayor respuesta](top_respuesta.png)

Los 50 receptores con un cambio de 4 veces o más en alguna condición. El bloque de la izquierda
(riñón cefálico del experimento 1) concentra casi todos los cambios; el del medio (branquia) está
casi plano.

## 3. Lo que sube de forma reproducible

Ocho receptores suben más de 2 veces en el riñón cefálico **en los dos experimentos**, que son
peces, infecciones y lotes distintos. Es el resultado más sólido del conjunto:

| Gen | Proteína | Familia | tier-0 | exp. 1 (EM-90 / LF-89 / mezcla) | exp. 2 (T LF-89 / T EM-90) |
|---|---|---|---|---|---|
| `LOC106595495` | Complemento C3 | complemento | sí | 1,06 / 2,41 / 3,81 | 3,05 / 3,50 |
| `LOC106573398` | Complemento C4 | complemento | no | 0,27 / 1,09 / 3,19 | 2,57 / 3,00 |
| `c9` | Complemento C9 | complemento | no | 0,60 / 0,51 / 3,51 | 2,52 / 3,23 |
| `adam28` | ADAM28 | integrina/ADAM | no | 2,53 / 2,74 / 2,10 | 1,66 / 2,18 |
| `LOC106612150` | integrina | integrina | no | 1,64 / 1,32 / 1,48 | 0,72 / 1,86 |
| `LOC106573839` | TLR12 | TLR | no | 0 / 1,30 / 2,32 | 2,73 / 0 |
| `LOC123726642` | lectina tipo C | lectina C | no | 0,78 / 1,71 / 1,84 | 0,82 / 1,19 |
| `LOC106591402` | IL-18Rap-like | citoquina | no | 1,43 / 1,52 / 1,52 | 1,78 / 1,77 |

Valores en log2 del cambio frente al control del experimento correspondiente.

El complemento es el eje claro: C3, C4 y C9 suben juntos en los dos experimentos, y en la
cohabitación se les suma el receptor de anafilatoxina **`c3ar1`** (tier-0), que sube entre 2,5 y
20 veces (log2FC 1,33 a 4,31) pero no se mueve en el experimento 1. Esto encaja con una
activación de la vía clásica/alternativa sostenida en el riñón cefálico.

En sentido contrario, el único receptor que baja de forma reproducible es **cadherina-1**
(`LOC106587268`, tier-0): −1,38 a −0,79 en el experimento 1 y hasta −3,21 con EM-90 en
cohabitación. Es además uno de los receptores más abundantes de la branquia en el control
(30.594 TPM dentro del panel), donde no se mueve.

## 4. El panel tier-0

![Panel tier-0](tier0.png)

De los 31 receptores del tier-0 presentes en la tabla, 27 tienen dato en algún contraste y cuatro
no se expresan en ninguno (`LOC106605325`, `tlr9` `A0A1S2WYV2`, `LOC106568508`, `tfr2`).

Los que se mueven:

- **C3 (`LOC106595495`)**: sube en los tres tejidos/experimentos. El mejor candidato del panel.
- **c3ar1**: sube solo en cohabitación, hasta 20 veces en cohabitantes de EM-90.
- **tfr1a** (receptor de transferrina 1): sube 3 a 4,5 veces en el riñón cefálico del experimento 1
  (1,68 a 2,19) y 2 veces en la cohabitación; es un patrón esperable de secuestro de hierro.
- **tlr1** y **tlr2**: suben 2 a 4 veces en el riñón cefálico del experimento 1, pero no en la
  cohabitación.
- **cadherina-1** y **MARCO (`LOC106582060`)**: bajan en el experimento 1 (−1,4 ambos).
- **stab1, stab2, factor H, sialoadhesina, cd74a**: sin cambio apreciable.

Ocho de los 30 receptores más abundantes del riñón cefálico son del tier-0, así que el panel no
está mal escogido en cuanto a abundancia: encabezan `cd74a` (160.748 TPM dentro del panel),
MARCO (79.990), stabilina-1 (21.359), cadherina-1 (15.515) y el factor H (11.064).

## 5. Genogrupo frente a vía de infección

![Comparación de genogrupos](genogrupos.png)

**Dentro de cada experimento los dos genogrupos se parecen mucho.** En el experimento 1 las
respuestas de LF-89 y EM-90 en el riñón cefálico van casi juntas (r = 0,85, n = 150) y la mezcla
no se separa de ninguna de las dos (r = 0,85 y 0,88). En la cohabitación la correlación entre
LF-89 y EM-90 es algo menor (r = 0,65 en troyanos, 0,66 en cohabitantes), pero con un solo pez
por condición esa dispersión extra no se puede separar de la variación entre individuos.

**Entre experimentos, en cambio, el mismo genogrupo no se reconoce.** Ahora que se sabe la
correspondencia se puede cruzar directamente, y el resultado es que no hay acuerdo:

| Comparación en riñón cefálico | n | r |
|---|---|---|
| EM-90 exp. 1 contra EM-90 cohabitación | 120 | 0,13 |
| LF-89 exp. 1 contra LF-89 cohabitación | 120 | 0,11 |
| EM-90 exp. 1 contra LF-89 cohabitación | 120 | 0,06 |
| LF-89 exp. 1 contra EM-90 cohabitación | 120 | 0,10 |

Ninguna correlación es distinta de cero de forma apreciable (p entre 0,15 y 0,52), y la del mismo
genogrupo no es mayor que la del cruzado. Dicho de otro modo: **el diseño experimental (inyección
frente a cohabitación, y el momento del muestreo) manda sobre el genogrupo**. Lo que se repite
entre experimentos son los ocho receptores de la sección 3, no el perfil completo.

Las diferencias entre genogrupos más marcadas están todas en la cohabitación:

- **cadherina-1** (`LOC106587268`, tier-0): −3,21 con EM-90 frente a 0,02 con LF-89 en troyanos,
  y −2,87 frente a 0,48 en cohabitantes. En el experimento 1 baja con los dos genogrupos.
- **integrina alfa-6** (`LOC106581763`): −3,44 con EM-90 frente a −1,03 con LF-89 en troyanos.
- **`c3ar1`** sube más con EM-90 (4,31 en cohabitantes) que con LF-89 (1,94).
- **TLR12** (`LOC106573839`): +2,73 con LF-89 en troyanos y sin cambio con EM-90, pero en el
  experimento 1 el patrón se invierte (1,30 con LF-89, 0 con EM-90), así que no es consistente.

La caída de cadherina-1 y de integrina alfa-6 con EM-90, y no con LF-89, es la única diferencia
de genogrupo que aparece en los dos tipos de pez de la cohabitación. Vale la pena mirarla con
réplicas: son dos receptores de adhesión, justo el tipo de blanco que interesa al co-folding.

## 6. Qué significa para el screening de antígenos

Para el paso 3 (co-folding con Boltz), estos datos sirven para tres cosas:

1. **Descartar receptores que no se expresan.** 35 de los 214 no se detectan en ningún tejido, y
   cuatro de ellos son del tier-0. Plegar pares contra receptores que el pez no expresa en el
   tejido de la infección es gasto de GPU.
2. **Subir de prioridad los receptores inducidos por la infección.** C3, C4, C9, c3ar1, tfr1a,
   tlr1, tlr2 y adam28 suben en el tejido donde *P. salmonis* se replica. C3 y c3ar1 son además
   del tier-0 y tienen ligandos bacterianos conocidos.
3. **No ponderar por genogrupo.** Como la respuesta del hospedador no distingue LF-89 de EM-90
   dentro de un mismo experimento, la diferenciación entre genogrupos tiene que seguir viniendo
   del lado del patógeno (los 349 clusters diferenciales del paso 1), no de la expresión del
   salmón. Las dos excepciones a vigilar son cadherina-1 e integrina alfa-6.

La tabla `prioridad_receptores_HK.csv` ordena los 214 por abundancia basal en el riñón cefálico y
añade la respuesta media en cada experimento, para usarla como entrada del score compuesto del
paso 4.

## 7. Qué haría falta para ir más lejos

- **Réplicas.** Sin ellas no hay inferencia posible. Si existen más peces por condición y solo se
  exportó uno, con las réplicas se puede correr DESeq2 o edgeR y dar valores p y tasas de falso
  descubrimiento. Es lo que haría falta para sostener la diferencia de cadherina-1 entre
  genogrupos.
- **La cuantificación contra el transcriptoma completo**, no contra el panel. Con la matriz de
  todos los genes se puede normalizar bien y, de paso, mirar interferón, citoquinas y marcadores
  de carga bacteriana, que dirían cuán infectado estaba cada pez y explicarían por qué los dos
  experimentos no se parecen.

## Archivos

- `log2FC_receptores.csv` — los 214 receptores con el log2 del cambio en las diez condiciones.
- `prioridad_receptores_HK.csv` — lo mismo más la abundancia basal en riñón cefálico y la respuesta media por experimento.
- `tier0.png`, `top_respuesta.png`, `genogrupos.png` — las tres figuras de arriba.
"""
open('resultados_expresion/REPORT.md','w').write(rep)

import shutil, os
dest='/mnt/project-files/paso5'
pairs=[('log2FC_receptores.csv','paso5_log2FC_receptores.csv'),
       ('prioridad_receptores_HK.csv','paso5_prioridad_receptores_HK.csv'),
       ('tier0.png','paso5_tier0-2.png'),
       ('top_respuesta.png','paso5_top_respuesta-2.png'),
       ('genogrupos.png','paso5_genogrupos-2.png')]
# conservar la versión anterior del informe
shutil.copy(os.path.join(dest,'paso5_expresion_receptores_informe.md'),
            os.path.join(dest,'paso5_expresion_receptores_informe-old-1.md'))
s=rep
for a,b in pairs[2:]: s=s.replace(f']({a})',f']({b})')
open('resultados_expresion/_copia_informe.md','w').write(s)
shutil.copy('resultados_expresion/_copia_informe.md', os.path.join(dest,'paso5_expresion_receptores_informe.md'))
for a,b in pairs: shutil.copy('resultados_expresion/'+a, os.path.join(dest,b))
print(sorted(os.listdir(dest)))

