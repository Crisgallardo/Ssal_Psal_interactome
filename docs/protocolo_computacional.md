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

El panel tier-0 de 2.3 es por literatura. El corte final del panel es empírico y se hace
con tres fuentes de expresión del investigador: single-cell de riñón cefálico, dos
experimentos bulk previos y un RNA-seq con réplicas cuantificado con Salmon contra
`GCF_905237065.1_Ssal_v3.1` y analizado con DESeq2.

Dos reglas metodológicas que salieron de ese trabajo y valen más allá de este proyecto:

1. **Ninguna abundancia se interpreta sobre un universo cerrado de genes.** Normalizar el
   TPM dentro del panel (sumar un millón sobre 214 genes) hace que un gen de abundancia
   absoluta ínfima parezca abundante. Siempre contra el transcriptoma completo.
2. **El filtro de expresión va antes del co-folding**, no después: plegar pares contra
   receptores que el pez no expresa en el tejido relevante es gasto de GPU.

Los datos, los informes y la tabla del set final de receptores son material no publicado
y están en el repositorio privado del proyecto, no aquí.

### 2.5 Pendiente

- Las entradas de UniProt para integrina beta-1 (360 aa) y beta-3 (131 aa) están
  truncadas; hay que tomar esas secuencias del proteoma RefSeq Ssal_v3.1 antes de
  plegarlas.

---

## 3. Co-folding e inmunoinformática

Terminado. El conjunto de pares concreto depende del filtro por expresión y vive en el
repositorio privado; aquí queda el método y la calibración.

### 3.1 Preparación de las cadenas

Cada receptor se recorta a su ectodominio según la topología anotada: la proteína madura
si es secretada; del final del péptido señal hasta la hélice transmembrana si es tipo I;
del final de la TM al C-terminal si es tipo II; sin recorte si es politópica. Los
ectodominios de más de 700 aa se parten en fragmentos guiados por los dominios anotados,
con 20 aa de solape, para que ningún par pase de unos 2.000 tokens. La cola
citoplasmática y la TM no participan del contacto y solo consumen tokens.

### 3.2 Un MSA por proteína, no por par

Calcular el MSA por par multiplica el trabajo por dos órdenes de magnitud; por proteína
son tantas búsquedas como cadenas únicas. Los YAML de Boltz apuntan a
`msa/<chain_id>.a3m`, generado una sola vez. La búsqueda de MSA es más cara que el
plegamiento, así que esta decisión es la que hace viable el tamizaje.

### 3.3 Distribución nula obligatoria

Un brazo de proteínas señuelo, plegadas contra las mismas cadenas del hospedador, fija
empíricamente los umbrales de ipTM y de PAE de interfaz. Sin él la tasa de falsos
positivos del co-folding no es interpretable y cualquier corte sería arbitrario.

### 3.4 Dónde corre

En UW Hyak Klone, partición preemptible `ckpt-all`, no en Modal: al tamaño que alcanzó el
conjunto, Modal consumiría el tope de 900 USD autorizado completo. El pipeline está en
`scripts/cofold_klone/`. Dos cosas resultaron imprescindibles en el clúster: los nodos de
cómputo no tienen salida a internet, así que los MSA por cadena se calculan fuera y se
sincronizan; y hay que pasar `--write_full_pae` explícitamente, porque sin las matrices PAE
completas no se pueden calcular `pDockQ2` ni `ipSAE`.

### 3.5 Calibración del nulo: lo que enseñó el brazo de señuelos

Tres resultados que cambian cómo se lee cualquier tamizaje de co-folding de este tipo:

1. **`pDockQ` se satura y no discrimina.** En los negativos, mínimo 0,7417 y mediana, p95,
   p99 y máximo todos en 0,742. Las métricas que sí separan son las que usan la matriz PAE:
   `pDockQ2`, `ipSAE` e `iptm_cross`.
2. **El MSA superficial infla el score.** Los señuelos con composición permutada y `msa:
   empty` dan un p99 de `iptm_cross` de 0,835 y de `ipSAE` de 0,801, frente a 0,636 y 0,340
   en los señuelos biológicos con MSA profundo. Las proteínas huérfanas del patógeno
   (MSA de 1 a 10 secuencias) muestran la misma inflación. Hay que calibrar por separado:
   las cadenas con MSA ≥ 50 contra los señuelos biológicos, y las de MSA < 50 contra los
   permutados.
3. **El umbral tiene que ser por receptor además de global.** Cada receptor tiene su propio
   máximo en el nulo, y un acierto que no lo supera no es un acierto para ese receptor.

Umbrales empíricos de este tamizaje (percentil 99 de los señuelos biológicos):
`iptm_cross` > 0,6358, `pDockQ2` > 0,0421, `ipSAE` > 0,3397. Con ellos, ningún señuelo
biológico pasa las tres métricas a la vez.

### 3.6 Validación multi-semilla

Pasar el umbral con una semilla no basta: dos tercios de los candidatos calibrados no se
reproducen. Cada candidato se repliega con 3 semillas independientes × 3 muestras de
difusión (9 modelos), y se exige que la mediana de las tres métricas supere el nulo y que
la interfaz se repita entre semillas (índice de Jaccard de los residuos de contacto ≥ 0,60
para el primer nivel, ≥ 0,56 para el segundo). Para un receptor politópico hay un control
más: proyectar la interfaz sobre el eje del receptor y comprobar que el contacto cae en la
cara extracelular y no en la intracelular. Y como las secuencias se pliegan completas, hay
que medir qué fracción de la interfaz cae en el dominio maduro: lo que se apoya en el
péptido señal no existe en la proteína recombinante.

### 3.7 Después del co-folding

- Estructuras de los antígenos, necesarias para epítopos conformacionales. La cadena del
  antígeno extraída del complejo sirve como modelo monomérico.
- Epítopos B lineales y conformacionales. BepiPred-3.0 y DiscoTope-3.0 son la referencia,
  pero necesitan descarga con licencia; donde no estén disponibles se usan sustitutos
  documentados (consenso de las escalas de Parker, Emini, Chou-Fasman, Karplus-Schulz y
  Kolaskar-Tongaonkar para los lineales; accesibilidad relativa por residuo más
  hidrofilicidad de entorno para los conformacionales) y se declara la sustitución: el
  orden relativo es utilizable, los valores absolutos no son comparables.
- Epítopos T: limitación conocida. Los predictores de MHC están entrenados en humano y
  ratón y no hay equivalente validado para los MHC de salmón. Esta evidencia será la más
  débil del conjunto y debe ponderarse como tal.

---

## 4. Score compuesto, lista corta y estrategia de clonación

Score y lista corta hechos; la estrategia de clonación queda pendiente. Los candidatos
concretos están en el repositorio privado; aquí queda el método.

- Cinco criterios normalizados a 0–1 y ponderados: interacción estructural 0,30, epítopos B
  predichos 0,20, expresión del receptor en el tejido relevante 0,20, conservación en ambos
  genogrupos 0,15, exposición y fracción de la interfaz en el dominio maduro 0,15. Los
  epítopos T no entran en el score. Un antígeno validado contra dos receptores distintos
  recibe un bono pequeño; cuando tiene varios pares se conserva el mejor.
- La lista corta se separa en dos bloques en vez de ser un solo ranking: núcleo, cuando las
  tres métricas medianas superan el nulo y al menos 5 de 9 modelos pasan el filtro completo,
  y secundario cuando la señal es buena en dos métricas pero no en las tres. Un score alto
  con evidencia estructural floja no es un candidato de primera línea.
- Lista corta de 8 a 15 antígenos, cada uno trazable hasta la evidencia que lo sostiene.
- Diseño de construcción: dominio extracelular soluble sin péptido señal ni hélices
  transmembrana, optimización de codones para el sistema de expresión elegido, tags y
  vector.
- Evaluación de las dos arquitecturas: cóctel de proteínas y quimera multiepítopo con
  cobertura de ambos genogrupos.

---

## Recursos de cómputo

- Local: descarga, ANI, clustering, cuantificación RNA-seq, análisis single-cell y
  análisis de tablas.
- Modal (workspace `crisgallardo`, environment `3D_Serpin`): predicción de localización
  subcelular con GPU (TMbed). El token del MCP no tiene permiso para crear environments, así
  que todo se nombra con el prefijo `psal-` (app `psal-surfaceome`, volumen
  `psal-screening`) para no mezclarse con el proyecto de serpinas.
- Clúster SLURM de la Universidad de Washington: co-folding con Boltz.
