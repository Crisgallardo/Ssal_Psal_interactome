# Inventario y control de calidad — single-cell de riñón cefálico (INCA2001)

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

Confirmado por Cristian: **el genogrupo que falló fue el A, no el B**. Las carpetas se leen tal cual: `01_Ctrl` = control, `02_AB` = mezcla de genogrupos A+B, `03_B` = genogrupo B. No hay condición de genogrupo A solo, así que las comparaciones posibles son control vs. B y control vs. A+B.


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

![UMAP de la muestra 02](figuras/umap_02AB_tipos.png)

Las trece poblaciones de la muestra 02, con el número de células de cada una.

Aparecen los dos componentes propios del riñón cefálico (interrenal esteroidogénico y cromafín) además del tejido hematopoyético, así que el muestreo del órgano fue correcto. Los eritrocitos son la fuente más probable del ARN ambiental: las hemoglobinas encabezan el perfil del fondo.

El cluster mayor, 986 células, no se puede anotar: sus marcadores son genes `LOC1458…` sin caracterizar de la anotación nueva de fSalSal1, más `zpd`. No es ruido (tiene la mediana más alta de UMI y genes, 2.677 y 2.238, y la fracción ambiental más baja). Queda por identificar.

## 8. Mapeo de receptores

`mapeo_receptores_fsalsal1.csv` relaciona los 216 receptores curados con su feature en la matriz. **161 tienen equivalencia, 29 de los 32 tier-0.** Los 55 restantes son parálogos de MHC I/II, TLR18–22 y receptores de quimioquina cuyas entradas de UniProt no traen símbolo de gen; se recuperan alineando sus secuencias contra el proteoma de fSalSal1.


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
| cd74a | CD74 molecule, major histocompatibility complex, cla | MHC clase II | 76.1 | sí |
| LOC106582060 | Macrophage receptor MARCO isoform X1 (Macrophage rec | receptor scavenger | 48.2 | sí |
| tfr1a | Transferrin receptor protein 1 | transferrina / hierro | 45.7 | sí |
| c6.2 | Complement component C6 precursor | complemento (receptor/componente) | 42.3 | no |
| c1qa | Complement C1q subcomponent subunit A precursor | complemento (receptor/componente) | 34.8 | no |
| LOC106588086 | Integrin alpha-L isoform X1 | integrina | 33.9 | no |
| stab1 | Stabilin-1 | receptor scavenger | 29.2 | sí |
| LOC106602819 | Integrin alpha-X isoform X1 | integrina | 22.7 | sí |
| stab2 | Stabilin-2 isoform X1 | receptor scavenger | 20.8 | sí |
| il6ra | Interleukin-6 receptor subunit alpha | receptor de quimioquina/citoquina | 19.9 | no |
| LOC106583003 | Complement decay-accelerating factor isoform X1 | complemento (receptor/componente) | 13.1 | sí |
| LOC106579287 | Disintegrin and metalloproteinase domain-containing  | integrina | 12.2 | no |
| LOC106564936 | LOW QUALITY PROTEIN: integrin alpha-L | integrina | 10.8 | no |
| LOC106575134 | Integrin alpha-4 isoform X1 | integrina | 10.2 | no |
| cxcr4 | C-X-C chemokine receptor type 4 | receptor de quimioquina/citoquina | 9.5 | no |
| LOC106581895 | Interferon alpha/beta receptor 1a isoform X1 | receptor de quimioquina/citoquina | 8.2 | no |
| il31r | Interleukin-31 receptor A | receptor de quimioquina/citoquina | 7.8 | no |
| LOC106603109 | Interleukin-13 receptor subunit alpha-2 isoform X1 | receptor de quimioquina/citoquina | 7.5 | no |
| tlr1 | Toll-like receptor 1 | TLR | 6.4 | sí |
| ifngr1l2 | Interferon gamma receptor 1-like 2 isoform X1 | receptor de quimioquina/citoquina | 6.0 | no |
| il12rb2 | Interleukin-12 receptor subunit beta-2 isoform X1 | receptor de quimioquina/citoquina | 5.9 | no |
| LOC106609274 | Interleukin-15 receptor subunit alpha isoform X1 | receptor de quimioquina/citoquina | 5.5 | no |
| c7a | Complement component C7 | complemento (receptor/componente) | 5.0 | no |

![Enriquecimiento por tipo celular](figuras/receptores_por_tipo.png)

Enriquecimiento de los 18 receptores más detectados por tipo celular, como log2 del cociente entre la detección en el tipo y la detección global.

Lo que se sostiene: **stabilin-1 y stabilin-2 en el endotelio scavenger** (1,3 y 1,6 en log2), **C1q e integrina alfa-X en macrófagos** (0,9 y 1,2), el receptor de IL-13 alfa-2 y el componente C6 en el estroma, y el receptor de transferrina 1a en eritrocitos. `cd74a` y MARCO se detectan en muchas células pero sin enriquecimiento en ningún tipo, lo que en estos datos es la firma del fondo residual más que de expresión ubicua.

**Límite honesto:** con cerca de la mitad de los UMI procedentes del fondo y una profundidad de 700–2.000 UMI por célula, esta tabla sirve para **descartar** receptores (los 32 que no aparecen en ninguna célula difícilmente son dianas útiles en riñón cefálico) y para **priorizar** los que muestran enriquecimiento claro en un tipo celular. No sirve para afirmar que un receptor con detección baja esté ausente de verdad.
