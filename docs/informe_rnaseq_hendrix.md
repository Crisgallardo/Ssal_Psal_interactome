# Cuantificación RNA-seq del desafío con *P. salmonis* contra Ssal_v3.1

Set `RNA-seq_hendrix`, 9 peces individuales. Análisis corrido localmente el 29 de diciembre de 2026.

---

## 1. Lo que hay que saber primero

**El set tiene 3 réplicas por condición, no 10.** La carpeta contiene 9 muestras, no los 30 peces que se asumían al planificar: `H_M_1..3` (moribundos, susceptibles), `H_S_1..3` (sobrevivientes, resistentes) y `H_T0_1..3` (tiempo 0). Con n=3 DESeq2 es válido y es el mínimo estándar, pero la potencia alcanza para cambios moderados a grandes, no sutiles. Aun así es el primer set del proyecto que permite inferencia estadística real, a diferencia de los dos experimentos del paso 5 que no tenían réplicas.

**Los grupos se separan limpiamente**, así que los contrastes son interpretables. Esa era la pregunta que había que responder antes de creerle a cualquier lista de genes.

---

## 2. Datos y calidad

Illumina NovaSeq X Plus, pareadas de 151 pb, todas de la misma celda de flujo y carril (`25F23TLT4`, carril 3), de modo que no hay efecto de lote confundido con la condición. Librería **ISR**, o sea mRNA con selección de poli-A y hebra reversa. Este dato importa para la sección del genogrupo.

| | |
|---|---|
| Pares de lecturas de entrada | 215.524.621 |
| Pares retenidos tras el recorte | 209.750.874 (97,3%) |
| Q30 antes / después | 95% / 96% |
| Lecturas con adaptador | 23% a 29% |
| Tasa de mapeo contra Ssal_v3.1 | 81,1% a 88,7% |

El 23 a 29% de lecturas con adaptador indica bastante lectura corrida por insertos cortos: el recorte no era opcional. Las tres muestras de sobrevivientes mapean algo más bajo (81 a 85%) que el resto (87 a 89%), diferencia que no se explica por carga bacteriana (ver sección 5) y que probablemente refleja transcritos no anotados en la referencia.

Referencia: `GCF_905237065.1_Ssal_v3.1`, índice de Salmon decoy-aware con el genoma completo como señuelo, k=31. Se usó Salmon por alineamiento selectivo y no STAR porque un índice de STAR para el genoma de casi 3 Gb no cabe en los 24 GB de RAM de la máquina.

---

## 3. Estructura de los grupos

El PCA sobre los 2000 genes más variables da **PC1 = 70,8%** y **PC2 = 18,6%**. La correlación media de Spearman **dentro** de grupo es 0,964 y **entre** grupos 0,880.

Las réplicas se agrupan de forma muy estrecha: los tres moribundos caen prácticamente encima unos de otros (PC1 de -100,3, -100,8 y -100,6) y los tres sobrevivientes también (+130,9, +164,0, +155,3). Esto confirma que los 10.882 genes diferenciales del contraste principal reflejan una diferencia biológica real y no ruido de un diseño chico.

**Un detalle que conviene tener presente:** `H_T0_2` es atípica en PC2 (-151 frente a +0,7 y -11,4 de las otras dos T0) y correlaciona peor con sus pares (0,910 y 0,918, contra 0,972 entre `H_T0_1` y `H_T0_3`). No la saqué, porque con n=3 eliminarla deja el grupo en n=2 y los contrastes contra tiempo 0 pierden casi toda su potencia. Pero los contrastes que involucran T0 hay que leerlos con algo más de cautela que el contraste principal.

**Algo biológicamente interesante:** sobre PC1 los moribundos quedan más cerca del tiempo 0 que los sobrevivientes. Consistente con eso, los sobrevivientes difieren más del basal (8.783 genes) que los moribundos (6.558). Es decir, el perfil de los sobrevivientes es el que más se aleja del estado inicial, lo que sugiere una respuesta activa y sostenida, mientras que los moribundos no logran montarla en la misma medida.

![PCA y correlación](figuras/qc_pca_correlacion.png)

---

## 4. Expresión diferencial

| Contraste | Genes testeados | Significativos (padj<0,05, \|LFC\|>1) | Arriba | Abajo |
|---|---|---|---|---|
| **Resistentes vs susceptibles** | 37.239 | **10.882** | 7.156 | 3.726 |
| Resistentes vs tiempo 0 | 35.771 | 8.783 | 5.367 | 3.416 |
| Susceptibles vs tiempo 0 | 35.771 | 6.558 | 2.293 | 4.265 |

### Receptores del panel curado

Antes de cruzar hay un problema del panel que hay que resolver. **Las 214 secuencias CDS colapsan en 193 transcritos únicos y 184 genes únicos**, porque el panel arrastra entradas duplicadas: para varios genes conviven una entrada legada de UniProt con símbolo tipo proteína (`C1QC`, `I20RA`, `CO6`, `IL31R`, `ITB3`) y una entrada RefSeq en minúsculas (`c1qa`, `il20ra`, `c6.2`, `il31r`) que apuntan al mismo transcrito. Son unos 19 pares. **Si el score compuesto del paso 4 los trata como receptores independientes, esos genes pesan el doble.** El mapeo con las colisiones marcadas está en `panel216_to_Ssal_v3.1.csv`.

Colapsando por gen de referencia, en resistentes contra susceptibles:

- **164** receptores únicos con dato de expresión
- **64** significativos (39 altos en resistentes, 25 altos en susceptibles)
- **9** de ellos del tier-0

Por familia, los TLR son los que más se mueven en proporción:

| Familia | En el panel | Significativos |
|---|---|---|
| TLR | 20 | **11 (55%)** |
| Receptor de quimioquina/citoquina | 54 | 23 (43%) |
| Integrina | 34 | 13 (38%) |
| Receptor scavenger | 11 | 5 (45%) |
| Lectina tipo C | 18 | 6 (33%) |
| Complemento | 15 | 2 (13%) |
| Mucina / glicoproteína | 5 | 2 (40%) |

### Tier-0 significativos, resistentes vs susceptibles

| Gen | Familia | log2FC | padj |
|---|---|---|---|
| `stab2` | Receptor scavenger | −2,32 | 5,9e−24 |
| `stab1` | Receptor scavenger | −1,83 | 3,4e−13 |
| `LOC106565237` | Integrina | **+3,64** | 6,8e−12 |
| `LOC106582060` | Receptor scavenger | −1,32 | 9,5e−07 |
| `cd74a` | MHC clase II | **+1,18** | 2,0e−06 |
| `LOC106612859` | Receptor scavenger | −1,15 | 1,1e−05 |
| `tfr1a` | Transferrina / hierro | −1,02 | 1,9e−05 |
| `c3ar1` | Complemento | −1,83 | 2,1e−05 |
| `tlr2` | TLR | **+1,57** | 4,3e−04 |

El patrón más consistente del tier-0 es que **los cuatro receptores scavenger están todos más altos en los susceptibles**, junto con `tfr1a` (captación de hierro) y `c3ar1`. En la dirección opuesta, `tlr2` y `cd74a` (cadena invariante del MHC II, o sea presentación antigénica) están más altos en los resistentes. Es una lectura coherente con que los resistentes sostienen presentación antigénica mientras los moribundos quedan en un perfil de captación y depuración.

Fuera del tier-0, lo más extremo es `il1r2` con log2FC de −7,05 y padj de 3,7e−67, muy alto en los susceptibles. `il1r2` es el receptor señuelo de IL-1β, que secuestra la citoquina sin señalizar; su inducción masiva en los peces que mueren encaja con una supresión de la señalización inflamatoria. Al otro lado, `muc13b` sube +7,47 en los resistentes.

![Receptores](figuras/receptores_R_vs_S.png)

---

## 5. Genogrupo

**La carga bacteriana aparece solo en los moribundos**, lo que valida internamente el diseño del desafío:

| Muestra | Grupo | Lecturas LF-89 | Lecturas EM-90 | ppm LF-89 | % a favor de LF-89 |
|---|---|---|---|---|---|
| H_T0_1 | Tiempo 0 | 23 | 0 | 0,45 | — |
| H_T0_2 | Tiempo 0 | 25 | 0 | 0,54 | — |
| H_T0_3 | Tiempo 0 | 16 | 0 | 0,36 | — |
| H_S_1 | Sobreviviente | 48 | 2 | 0,81 | — |
| H_S_2 | Sobreviviente | 19 | 0 | 0,37 | — |
| H_S_3 | Sobreviviente | 20 | 0 | 0,33 | — |
| **H_M_1** | **Moribundo** | **769** | 115 | 15,18 | **87,0%** |
| **H_M_2** | **Moribundo** | **5.412** | 515 | 94,84 | **91,3%** |
| **H_M_3** | **Moribundo** | **3.514** | 409 | 57,90 | **89,6%** |

Los moribundos tienen **163 veces** más lecturas de *P. salmonis* que el fondo de T0 y sobrevivientes. Los sobrevivientes están al nivel del fondo, es decir habían despejado la infección o nunca llegaron a carga alta.

En los tres moribundos, de forma independiente y consistente, **entre 87,0% y 91,3% de las lecturas favorecen a LF-89 por sobre EM-90**. La evidencia es **compatible con LF-89**, que es además lo que se sospechaba del desafío.

**Pero hay que calificar esta conclusión, y prefiero decirlo que dar un número limpio:**

1. La asignación descansa en el mapeo relativo contra dos genomas de distinta calidad de ensamblaje (LF-89 a nivel de scaffold, EM-90 completo), lo que puede introducir sesgo. La dirección es consistente en los tres peces, que es lo que le da peso.
2. Los **25 marcadores diferenciales del paso 3**, que son la evidencia más limpia por ser de presencia/ausencia, aportaron solo **2 lecturas informativas** en total, ambas sobre marcadores `solo-LF89` y ninguna sobre marcadores `solo-EM90`. Apunta en la misma dirección, pero con 2 lecturas no sostiene por sí sola una asignación.
3. **La causa de fondo es la química de la librería.** Es mRNA con selección de poli-A, y el mRNA bacteriano no está poliadenilado, así que los transcritos de *P. salmonis* se depletan casi por completo. Por eso las cifras absolutas son de cientos a miles de lecturas y no de cientos de miles. **La carga bacteriana aquí no es una medida de carga real**, solo sirve para comparar entre muestras del mismo tipo de librería.

Si se quiere una confirmación firme del genogrupo, lo que corresponde es PCR específica sobre el ADN de esas mismas muestras, no forzar más estas lecturas.

![Genogrupo](figuras/genogrupo.png)

---

## 6. Limitaciones

- **n=3 por grupo.** Potencia para efectos moderados a grandes. Los 10.882 genes del contraste principal son reales en el sentido de que los grupos se separan limpiamente, pero el tamaño del efecto de cada gen individual está estimado con poca precisión.
- **MHC mal resuelto.** De las 214 entradas del panel, 2 no mapean (`Q31589`/Mhc-Sasa y `M4VHR5`/daa) y 3 mapean parcialmente y quedaron marcadas como baja confianza (`Q2QEI2`/Sasa-ZE con solo 49% del largo alineado, `W8W3P2` con 43%, `Q2A132`/tlr22a con 81%). Todas son MHC. Es lo esperable: son loci muy polimórficos y los alelos legados no están representados en una anotación de referencia única. Como el MHC está en el tier-0, cualquier conclusión sobre MHC clase I y clase II de este análisis es incompleta. `cd74a` sí mapea bien y es MHC II, pero es la cadena invariante, no una molécula presentadora.
- **`H_T0_2` atípica**, lo que afecta a los contrastes contra tiempo 0 más que al contraste principal.
- **El panel tiene redundancia** que hay que colapsar antes de puntuar.
- **La librería no sirve para cuantificar al patógeno**, por la selección de poli-A.

---

## 7. Archivos

En el directorio de resultados del RNA-seq (equipo local):

| Archivo | Contenido |
|---|---|
| `de_R_vs_S.csv` | Expresión diferencial resistentes vs susceptibles, todos los genes |
| `de_S_vs_T0.csv`, `de_R_vs_T0.csv` | Contrastes contra tiempo 0 |
| `de_summary.csv` | Resumen de los tres contrastes |
| `panel_R_vs_S_colapsado.csv` | **Receptores del panel, una fila por gen, para el score del paso 4** |
| `panel_R_vs_S_ordenado.csv` | Igual pero sin colapsar, con las entradas duplicadas visibles |
| `panel_receptores_DE.csv` | Panel cruzado con los tres contrastes |
| `genogrupo_carga_final.csv` | Carga de *P. salmonis* y asignación por muestra |
| `counts_genes_raw.csv`, `counts_genes_normalized.csv`, `tpm_genes.csv` | Matrices de expresión |
| `salmon_mapping_rates.csv` | Tasas de mapeo |
| `../panel/panel216_to_Ssal_v3.1.csv` | Mapeo del panel con método, identidad y colisiones marcadas |
