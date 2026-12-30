# Protocolo computacional

Screening de antígenos de *Piscirickettsia salmonis* para una vacuna recombinante en
*Salmo salar*, con co-folding hospedador–patógeno como criterio de priorización.

Estado: en ejecución. Última actualización: 2026-12-30.

Este documento es el protocolo, no la bitácora. Cada decisión metodológica que se toma
queda aquí con su justificación y sus parámetros, de modo que el análisis sea
reproducible por otra persona a partir de este texto y de los scripts de `scripts/`.

---

## 0. Alcance y diseño general

El espacio completo de co-folding entre los dos proteomas (≈45.000 proteínas de
*S. salar* × ≈3.100 de *P. salmonis*) es del orden de 10⁸ pares y es inviable. El
diseño invierte el orden habitual: primero se reduce el lado del patógeno a su
surfaceome y secretoma, que es donde están los antígenos accesibles al sistema inmune,
y después se acota el lado del hospedador a receptores de inmunidad y adhesión
expresados en los tejidos y tipos celulares relevantes durante la infección. El
co-folding se aplica al final, sobre del orden de 10³–10⁴ pares, y sirve para
priorizar y para dar hipótesis mecanísticas, no como tamiz inicial.

Criterios de candidato, acordados con el investigador:

1. Evidencia de interacción con receptores del salmón (co-folding).
2. Exposición en superficie (localización subcelular predicha).
3. Conservación dentro del genogrupo y diferencias entre genogrupos.
4. Inmunogenicidad predicha (epítopos B y T).
5. Patrones de expresión durante la infección (datos del investigador).

Formato de vacuna a evaluar: cóctel de varias proteínas recombinantes y quimera
multiepítopo que cubra los dos genogrupos.

---

## 1. Pangenoma de *P. salmonis* y surfaceome etiquetado por genogrupo

### 1.1 Selección de genomas

Se consultó NCBI Datasets v2 para el taxón 1238 (*P. salmonis*). Hay 95 ensambles en
GenBank y 93 en RefSeq; los dos que faltan en RefSeq (`GCA_055812395.1` IDEVAC_LE13 y
`GCA_055812375.1` IDEVAC_PCH15, ambos de 2025, nivel contig) no tienen anotación
RefSeq y quedan fuera del análisis de pangenoma.

**Se trabaja sobre los 93 ensambles RefSeq.** La razón es que todos están anotados por
el mismo pipeline (PGAP), lo que da una anotación uniforme sin necesidad de re-anotar
con Prokka o Bakta. Re-anotar 95 genomas habría costado horas de cómputo para obtener
una uniformidad que RefSeq ya garantiza.

Archivos descargados por genoma: FASTA genómico, FASTA de proteínas y GFF3
(`include_annotation_type=GENOME_FASTA,PROT_FASTA,GENOME_GFF`).

### 1.2 Asignación de genogrupo

**Los metadatos de NCBI no son confiables para esto y no se usan.** Dos ensambles
depositados como cepa `LF-89` (`GCF_000297215.2`, scaffold, 2014; `GCF_000401515.2`,
contig, 2013) tienen 99,97% de ANI contra los genomas de referencia de EM-90 y solo
96% contra la cepa tipo de LF-89. Son EM-90 mal rotulados en la base de datos.

Procedimiento:

- ANI de todos contra todos (93 × 93) con `skani` (vía `pyskani` 0.3.0), sobre los
  FASTA genómicos.
- Matriz de distancia `D = 100 − ANI`, clustering jerárquico con enlace promedio
  (`scipy.cluster.hierarchy.linkage`, `method="average"`).
- El corte en k=2 aísla un solo genoma y no separa los genogrupos; el corte natural
  entre LF-89 y EM-90 está en **k=3**.
- La asignación se ancla en **ATCC VR-1361** (`GCF_000300295.4`), que es la cepa tipo
  de LF-89, y no en el campo `strain` de los demás ensambles.

Resultado:

| Grupo | n | ANI intragrupo (mediana) | ANI contra el otro genogrupo |
|---|---|---|---|
| LF-89 | 44 | 99,94% | 95,81% |
| EM-90 | 48 | 99,83% | 95,81% |
| NZRLO1 (Nueva Zelanda) | 1 | — | ≤92,93% |

`GCF_047948315.1` (NZRLO1, Ministry for Primary Industries, Nueva Zelanda) no
pertenece a ninguno de los dos genogrupos: su ANI máximo contra cualquier otro genoma
es 92,93%. Se excluye de la definición del core y se conserva como grupo externo, útil
para polarizar qué variantes son ancestrales.

El core y las frecuencias se calculan sobre los **92 genomas chilenos**.

### 1.3 Pangenoma

- FASTA combinado de las 288.745 proteínas de los 93 genomas, con el identificador
  prefijado por el ensamble (`GCF_xxx|WP_yyy`).
- Clustering con `mmseqs2 easy-cluster`, `--min-seq-id 0.9 -c 0.8 --cov-mode 0
  --cluster-mode 0`. Resultado: **11.286 clusters**.
- Matriz de presencia/ausencia por genoma y cluster.

Composición sobre los 92 genomas chilenos:

| Categoría | Definición | n |
|---|---|---|
| core | ≥99% de los genomas | 1.034 |
| soft-core | 95–99% | 700 |
| shell | 15–95% | 2.145 |
| cloud | <15% | 7.407 |

Presentes en ≥95% de **ambos** genogrupos: 1.624 clusters. Ese es el reservorio de
antígenos de cobertura universal.

Advertencia sobre el ruido: el 49,9% de los clusters del pangenoma son `hypothetical
protein`, y la nube está poblada de transposasas y elementos IS. La anotación
funcional no alcanza para decidir candidatos; por eso el peso recae en la predicción
estructural y el co-folding.

### 1.4 Validación de los clusters diferenciales

Un corte de clustering al 90% de identidad puede partir en dos un ortólogo que
simplemente divergió entre genogrupos, y eso se vería como presencia/ausencia. Para
distinguirlo se re-clusterizó todo el conjunto a **50% de identidad** (`--min-seq-id
0.5 -c 0.8`) y se comprobó si el cluster "específico" sigue ausente del otro
genogrupo a ese nivel.

De 497 clusters que parecían específicos de genogrupo (frecuencia ≥0,9 en uno y ≤0,1
en el otro), **148 resultaron ser ortólogos divergentes y no ausencias reales**.
Quedan 349 diferenciales validados: 91 de LF-89 y 258 de EM-90.

Esta prueba es obligatoria antes de reportar cualquier diferencia entre genogrupos.

Diferenciales de superficie que resisten la validación:

- **Presentes en LF-89, ausentes en EM-90**: lipoproteína DotD/TraH, DotG/IcmE/VirB10
  y la proteína de acoplamiento DotM/IcmP, todas del sistema de secreción tipo IVB
  Dot/Icm.
- **Presentes en EM-90, ausentes en LF-89**: proteína de superficie BspA con
  repeticiones ricas en leucina, y una flagelina.

(DotH/IcmK y las dos proteínas TonB aparecían como específicas al 90% pero tienen
ortólogo divergente en el otro genogrupo; el autotransportador de barril beta de
EM-90, también.)

### 1.5 Localización subcelular

SignalP 6 requiere licencia académica y DeepSig en conda está fijado a TensorFlow 2.2,
que ya no instala. Se usa **TMbed** (ProtT5-XL-U50 + CNN), que predice en un solo modelo
péptido señal, hélices transmembrana y hebras beta transmembrana, instalado desde
`git+https://github.com/BernhoferM/TMbed.git` y ejecutado en Modal sobre una GPU A10G
(`--out-format 0`, `--batch-size 4000`, pesos cacheados en el volumen `psal-screening`).

Se predicen las **30.441 secuencias distintas** por md5 (de 288.745 proteínas en total),
en 12 min 34 s de predicción. Cada secuencia se clasifica a partir de su cadena de
topología:

| clase | regla | proteínas |
|---|---|---|
| OMP (barril beta) | ≥1 hebra beta transmembrana | 382 |
| secretada/periplásmica | péptido señal y ninguna hélice TM | 1.767 |
| membrana con PS | péptido señal y ≥1 hélice TM | 350 |
| membrana interna | ≥1 hélice TM sin péptido señal | 4.265 |
| citoplasmática | ninguna de las anteriores | 23.677 |

Las tres primeras clases forman el **surfaceome/secretoma: 2.499 proteínas distintas**.

La topología se cruza con el pangenoma asignando a cada cluster la clase mayoritaria de
sus miembros. De los 11.286 clusters, **773 son de superficie** (117 OMP, 559
secretadas/periplásmicas, 97 de membrana con péptido señal). Por conservación sobre los
92 genomas chilenos:

| tipo | definición | clusters |
|---|---|---|
| core-ambos | ≥95% en LF-89 y en EM-90 | 181 |
| solo-LF89 | ≥90% en LF-89, ≤10% en EM-90, validado al 50% | 12 |
| solo-EM90 | ≥90% en EM-90, ≤10% en LF-89, validado al 50% | 13 |
| variable | el resto | 567 |

La tabla de los 206 clusters core y específicos está en
`results/surfaceome_psalmonis.csv`; la tabla completa de los 773, con el representante
de cada cluster, queda en el volumen `psal-screening` de Modal
(`out/surfaceome_all.csv`).

Los 181 core-ambos son el conjunto de partida para el co-folding, porque una vacuna que
cubra los dos genogrupos necesita antígenos presentes en ambos. Los 25 específicos se
reservan como marcadores de genogrupo, no como antígenos de la quimera. El
reclustering al 50% ya descartó los que parecían ausencias y eran ortólogos divergentes.

---

## 2. Lado del salmón y filtro por expresión

### 2.1 Universo de partida

Se descarga el índice completo de UniProt para el taxón 8030 (*Salmo salar*):
**90.179 entradas**, de las cuales solo 161 están revisadas en Swiss-Prot. Es decir, casi
toda la anotación del salmón es automática, y hay que tratarla como tal.

Sobre ese índice se aplica un filtro por términos GO y por nombre de familia
(receptor de señalización transmembrana, receptor de reconocimiento de patrones,
lectinas, adhesión celular, complemento, presentación de antígeno) más la exigencia de
estar en la membrana plasmática: quedan **1.501 entradas candidatas**.

### 2.2 Poda

Esas 1.501 no sirven como están: las cadherinas de desarrollo dominan la lista, los
NLR/NOD son intracelulares y el genoma pseudotetraploide del salmón multiplica cada gen
en parálogos casi idénticos. La poda es, en orden:

1. Exigir péptido señal o segmento transmembrana (expuesto al exterior): 1.359 de 1.501.
2. Descartar cadherinas, salvo cadherina-1/E-cadherina, que sí es receptor documentado
   de bacterias; las protocadherinas y la cadherina-2 son de adhesión homotípica entre
   células y no de reconocimiento de patógeno: quedan 825.
3. Quitar entradas no caracterizadas y fragmentos: 824.
4. Colapsar parálogos por nombre normalizado, un representante por gen (el más largo):
   224.
5. Quitar falsos positivos de la clasificación por familia (aciltransferasas etiquetadas
   como siglec, proteínas de membrana lisosomal): **216 receptores curados**.

El resultado está en `results/receptores_curados.csv`.

### 2.3 Panel tier-0 para el co-folding

216 receptores × 181 antígenos core son 39.096 pares, muy por encima del presupuesto de
GPU. Se define un panel **tier-0 de 32 receptores** con evidencia publicada de reconocer
bacterias Gram negativas o de ser usados por ellas como puerta de entrada
(`results/receptores_tier0.csv`):

| familia | n | ejemplos |
|---|---|---|
| receptor scavenger | 8 | MARCO, SR-A3, SR-A5, SR-BI, SCARF1, SCARF2, estabilina-1 y -2 |
| TLR | 7 | TLR1, TLR2, TLR2 tipo-1, TLR5, TLR9, TLR22 |
| complemento | 5 | C3, C3aR, receptor de C1q, factor H, DAF/CD55 |
| integrina | 3 | alfa-5, alfa-V, alfa-X |
| lectina tipo C | 2 | receptor de manosa de macrófago 1 y 2 |
| transferrina | 2 | TfR1, TfR2 |
| siglec | 1 | sialoadhesina |
| cadherina | 1 | cadherina-1 |
| MHC | 2 | clase I (UBA), cadena invariante CD74 de clase II |
| mucina | 1 | mucina-17 |

Esto deja **5.792 pares** de tamizaje, que caben en el presupuesto.

El factor H y DAF van en el panel por el lado contrario: no son puertas de entrada sino
reguladores del complemento que muchas bacterias secuestran para evadirlo, así que un
antígeno que los una es interesante justamente por eso.

### 2.4 Filtro por expresión

El panel tier-0 de 2.3 era por literatura. Con los datos de expresión del investigador
ya cargados, el corte del panel pasa a ser empírico. Tres fuentes, de menor a mayor
peso:

**(a) Single-cell de riñón cefálico (INCA2001).** Tres muestras (control, mezcla de
genogrupos A+B, genogrupo B), indexación combinatoria tipo split-pool, no 10x,
cuantificadas por el proveedor contra `GCF_965601325.1_fSalSal1`. La anotación de tipos
celulares del proveedor es de plantas y se descartó por completo; se rehízo la llamada
de células, se estimó el ARN ambiental con las hemoglobinas como gen testigo
(rho de 0,43 a 0,50, es decir cerca de la mitad de los UMI de una célula típica) y se
integraron las 49.779 células con harmony. Resultado: once tipos celulares anotados con
marcadores de teleósteos y el porcentaje de células que expresan cada receptor, por
tipo. Detalle y limitaciones en
[`inventario_qc_singlecell.md`](inventario_qc_singlecell.md); código en
[`scripts/qc_singlecell.py`](../scripts/qc_singlecell.py).

**(b) Dos experimentos bulk previos** (inyección y cohabitación; branquia y riñón
cefálico), diez condiciones, sin réplicas y con el TPM normalizado dentro del panel y no
contra el transcriptoma completo. Sirven para ordenar, no para inferir. Ver
[`paso5_expresion_receptores.md`](paso5_expresion_receptores.md) y
[`scripts/paso5_analisis_expresion.py`](../scripts/paso5_analisis_expresion.py).

**(c) RNA-seq con réplicas** (set `RNA-seq_hendrix`, 9 peces: 3 moribundos,
3 sobrevivientes, 3 de tiempo 0). Illumina NovaSeq X Plus, pareadas de 151 pb, misma
celda y carril. Cuantificación con Salmon decoy-aware (k=31) contra
`GCF_905237065.1_Ssal_v3.1` y expresión diferencial con DESeq2. Es la primera fuente del
proyecto con inferencia estadística real. Ver
[`informe_rnaseq_hendrix.md`](informe_rnaseq_hendrix.md).

La normalización interna al panel del paso 5 resultó ser un sesgo con consecuencias: el
C3 que ese paso había señalado como mejor candidato (`LOC106595495`) está prácticamente
apagado en el transcriptoma completo (0,09 TPM, padj 0,89), mientras que otros parálogos
de C3 sí responden. **Regla que queda del hallazgo: ninguna abundancia se interpreta
sobre un universo cerrado de genes; siempre contra el transcriptoma completo.** Aun así
la correlación entre ambos rankings es alta (rho = 0,737, n=184), de modo que el paso 5
falla en casos individuales y no en conjunto.

### 2.5 Set final de receptores para el co-folding

Integración de las tres fuentes por accesión de UniProt: 184 receptores únicos tras
colapsar la redundancia del panel. Filtro duro de expresión (TPM ≥ 1 en alguna
condición): **63 quedan fuera, 9 de ellos del tier-0**. Sobre los 121 restantes se
cuentan cinco líneas de evidencia (respuesta con soporte estadístico, reproducibilidad
entre los dos experimentos previos, expresión en macrófagos/monocitos, pertenencia al
tier-0 y abundancia); con tres o más líneas quedan 12.

Buscando en el transcriptoma completo genes de superficie fuertemente inducidos
(padj < 0,01, log2FC > 1,5, TPM ≥ 10 en moribundos) aparecen 39 que el panel no contenía,
de los cuales 11 son de contacto directo plausible con la superficie bacteriana
(C1q-like, lectina tipo C, scavenger, C7b, transferrina, VCAM1, TIM). El más alto
(`LOC106596487`, C1q-like 2) llega a 4.528 TPM en moribundos, tres veces el receptor más
abundante del panel curado.

**Set final: 23 receptores** = 12 del panel con ≥3 líneas + 11 extra-panel de contacto
directo. Tablas en `results/cofolding_set_final.csv`,
`results/cofolding_candidatos_priorizados.csv`,
`results/cofolding_candidatos_fuera_del_panel.csv`,
`results/cofolding_excluidos_no_expresados.csv` e
`results/integrado_receptores_todas_fuentes.csv`. Razonamiento completo en
[`informe_filtrado_cofolding.md`](informe_filtrado_cofolding.md).

Limitación que hay que arrastrar: el set prioriza para riñón cefálico y un momento de la
infección; los 63 excluidos lo son para ese tejido, no en absoluto.

### 2.6 Pendiente

- Las entradas de UniProt para integrina beta-1 (360 aa) y beta-3 (131 aa) están
  truncadas; hay que tomar esas secuencias del proteoma RefSeq Ssal_v3.1 antes de
  plegarlas.
- Curación manual de los 39 extra-panel: su clasificación es por anotación automática,
  no curada como la del paso 2.

---

## 3. Co-folding e inmunoinformática

### 3.1 Conjunto de predicciones

Los 23 receptores se recortaron a su ectodominio según la topología anotada (la proteína
madura si es secretada; del final del péptido señal a la TM si es tipo I; del final de la
TM al C-terminal si es tipo II; sin recorte si es politópica) y los ectodominios de más
de 700 aa se partieron en fragmentos guiados por los dominios anotados, con 20 aa de
solape, para que ningún par pase de unos 2.000 tokens. Así `stab1` y `stab2` quedan en
cuatro fragmentos cada uno y las integrinas alfa en dos (cabeza y tallo). De los 23
receptores salen **33 cadenas**.

| brazo | predicciones | para qué |
|---|---|---|
| Tamizaje | 5.973 | 33 cadenas del hospedador × 181 proteínas de superficie core |
| Nulo (señuelos) | 693 | 21 proteínas señuelo, para la distribución nula de ipTM/PAE |
| **Total** | **6.666** | sobre 235 cadenas únicas |

La distribución nula no es opcional: sin ella el ipTM del tamizaje no tiene umbral
interpretable.

### 3.2 Dos decisiones que condicionan el cómputo

- **Un MSA por proteína, no por par.** Por par serían 13.332 búsquedas; por proteína son
  235. Los YAML apuntan a `msa/<chain_id>.a3m`, generado una sola vez. La búsqueda de MSA
  es más cara que el plegamiento, así que esto es lo que hace viable el tamizaje.
- **Recorte a dominios**, descrito arriba: la cola citoplasmática y la hélice
  transmembrana no participan del contacto y consumen tokens. Mediana de 750 tokens por
  par, máximo 2.018; 207 pares por encima de 1.200, de modo que 40 GB de VRAM alcanzan.

### 3.3 Dónde corre

En el **clúster de la Universidad de Washington con SLURM**, no en Modal. Con 6.666
predicciones el costo en Modal queda justo en el tope de 900 USD autorizado, así que
dejó de ser la opción barata.

El paquete de entrada está en
[`scripts/cofolding_cluster/`](../scripts/cofolding_cluster/): README con el
procedimiento completo, scripts 01 a 05 (recorte de péptido señal, MSA, generación de
YAML, arreglo SLURM de Boltz, recolección de resultados), las tablas de cadenas y de
pares y diez YAML de ejemplo. El `sbatch` tiene dos variantes de entorno, por módulo
(`cuda/12.4 boltz`) o por venv propio (`$VENV_BOLTZ`), y todo lo que hay que editar está
marcado con `CAMBIAR_`. Las secuencias FASTA no se versionan (ver `.gitignore`); se
regeneran con [`construir_paquete.py`](../scripts/cofolding_cluster/construir_paquete.py).

### 3.4 Después del co-folding

- Estructuras monoméricas de los antígenos del surfaceome, necesarias para epítopos
  conformacionales.
- Epítopos B lineales y conformacionales (BepiPred, DiscoTope sobre la estructura).
- Epítopos T: limitación conocida. Los predictores de MHC están entrenados en humano y
  ratón y no hay equivalente validado para los MHC de salmón. Esta evidencia será la más
  débil del conjunto y debe ponderarse como tal.

---

## 4. Score compuesto, lista corta y estrategia de clonación

Pendiente.

- Ponderación explícita de los cinco criterios, con cada candidato trazable hasta la
  evidencia que lo sostiene.
- Lista corta de 8 a 15 antígenos.
- Diseño de construcción: dominio extracelular soluble sin péptido señal ni hélices
  transmembrana, optimización de codones para el sistema de expresión elegido, tags y
  vector.
- Evaluación de las dos arquitecturas: cóctel de proteínas y quimera multiepítopo con
  cobertura de ambos genogrupos.

---

## Recursos de cómputo

- Local: descarga, ANI, clustering, cuantificación RNA-seq (Salmon + DESeq2), análisis
  single-cell y análisis de tablas.
- Modal (workspace `crisgallardo`, environment `3D_Serpin`): predicción de localización
  subcelular con GPU (TMbed). El token del MCP no tiene permiso para crear environments,
  así que todo se nombra con el prefijo `psal-` (app `psal-surfaceome`, volumen
  `psal-screening`) para no mezclarse con el proyecto de serpinas.
- Clúster SLURM de la Universidad de Washington: co-folding con Boltz (6.666
  predicciones). Reemplaza a Modal para este paso, que allí costaría unos 900 USD, el
  tope autorizado completo.
