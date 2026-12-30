# Filtrado integrado de receptores previo al co-folding

Integración de las tres fuentes de expresión disponibles del proyecto, para decidir qué receptores de *S. salar* merecen tiempo de GPU en el co-folding. 29 de diciembre de 2026.

---

## 1. Qué se integró

| Fuente | Qué aporta | Limitación |
|---|---|---|
| **Nuevo RNA-seq** (este análisis) | log2FC y padj reales para 3 contrastes, TPM normalizado al **transcriptoma completo** | n=3 por grupo |
| **Paso 5**, dos experimentos bulk previos | log2FC en 10 condiciones (inyección y cohabitación, branquia y riñón cefálico) | Sin réplicas, sin valores p, **normalización interna al panel** |
| **Paso 4**, single-cell | % de células que expresan, desglosado en 12 tipos celulares | 140 de 184 receptores |

El accesión de UniProt sirve de clave limpia en las tres: los 214 del panel están en el paso 5 y 151 en el paso 4, sin pérdidas. Tras colapsar la redundancia del panel quedan **184 receptores únicos**, de los cuales 184 tienen TPM nuevo, 161 estadística de expresión diferencial, 184 datos del paso 5 y 140 single-cell.

El paso 5 pedía explícitamente dos cosas para poder avanzar: réplicas y cuantificación contra el transcriptoma completo en vez del panel. El nuevo set aporta ambas, y eso cambia conclusiones concretas.

---

## 2. El tejido, y por qué importa

No se asumió el tejido: se verificó con genes marcadores. El perfil es claramente **inmune y hematopoyético** (`lyz` 1.937 TPM, `cd74a` 1.204, `mpx` 111), sin señal de hígado (`fga` 0, `apoa1` 3), branquia ni músculo. Es compatible con riñón cefálico, que es el tejido del paso 5, y ambos coinciden en que `cd74a` es el receptor más abundante del panel, lo que da confianza para cruzarlos.

**Un hallazgo que sale de paso y vale por sí solo:** la globina ocupa el 24,4% del transcriptoma en tiempo 0 y el 22,2% en sobrevivientes, pero solo el **7,5% en los moribundos**. Tras la normalización de DESeq2 la caída persiste (≈5 veces menos), así que es una **reducción biológica real y no un efecto de composición**: concuerda con la anemia que caracteriza a la piscirickettsiosis, y es una validación independiente del estado de enfermedad. La normalización por mediana de razones es robusta a este cambio, de modo que los log2FC no quedan sesgados; el TPM crudo sí, y por eso la abundancia se lee siempre dentro de un mismo grupo.

---

## 3. El filtro

![Embudo de filtrado](figuras/cofolding_filtro.png)

**Filtro duro: que el receptor se exprese.** Con TPM ≥ 1 en alguna de las tres condiciones, **63 de los 184 quedan fuera**, incluidos **9 del tier-0**. Es exactamente lo que el paso 5 pedía evitar: plegar pares contra receptores que el pez no expresa es gasto de GPU.

La accesibilidad de superficie no discrimina: los 184 tienen dominio transmembrana o péptido señal, porque el panel ya se curó así. No se usó como filtro.

**Líneas de evidencia para priorizar** entre los 121 que sí se expresan:

| Línea | Criterio | Receptores |
|---|---|---|
| A | Respuesta a la infección con soporte estadístico (padj<0,05, \|LFC\|>1) | 72 |
| B | Reproducible en los dos experimentos previos del paso 5 | 5 |
| C | Expresado en macrófagos/monocitos (≥5% de células, paso 4) | 28 |
| D | Pertenece al tier-0 curado | 21 |
| E | Abundante (TPM ≥ 10) | 48 |

La línea C pesa porque *P. salmonis* se replica dentro de macrófagos, así que un receptor ausente de ese linaje difícilmente es la puerta de entrada.

Con **3 o más líneas** quedan **12 receptores** del panel.

---

## 4. Lo que cambia respecto del paso 5

Aquí está el resultado más importante de la integración, y conviene leerlo con cuidado porque corrige una prioridad previa.

### El C3 del panel es el parálogo equivocado

El paso 5 concluyó que **C3 (`LOC106595495`) era "el mejor candidato del panel"**. En el transcriptoma completo ese gen está **prácticamente apagado en este tejido: 0,09 TPM en tiempo 0, 0,16 en moribundos, padj 0,89.** No responde.

Pero la biología del paso 5 **no estaba equivocada, solo el gen escogido**. *S. salar* tiene varios parálogos de complemento C3, y los que sí responden son otros:

| Parálogo de C3 | TPM tiempo 0 | TPM moribundos | log2FC |
|---|---|---|---|
| `LOC106597357` | 0,97 | 9,05 | +2,69 |
| `LOC106605127` | 1,14 | 7,21 | +2,13 |
| `LOC106605128` | 0,06 | 2,94 | ≈ +5 |
| **`LOC106595495`** (el del panel) | **0,09** | **0,16** | **+0,41** |

Lo mismo pasa con C4: el del panel (`LOC106573398`) está en 0,23 TPM, mientras que `LOC106581002` y `LOC106612870` sí se expresan.

**Por qué ocurrió:** la normalización del paso 5 era interna al panel, es decir el TPM sumaba un millón sobre solo 214 genes. El propio informe del paso 5 lo advirtió. Un gen de abundancia absoluta ínfima puede mostrar un cambio grande dentro de ese universo cerrado.

### Pero el paso 5 no se equivocó en general

Hay que ser justo con la magnitud de la corrección. La correlación entre la abundancia basal del paso 5 y el TPM del transcriptoma completo es **rho = 0,737** (n=184), y 13 de los 20 receptores más abundantes coinciden, con `cd74a` y MARCO encabezando ambas listas. **El ranking del paso 5 es mayormente correcto; lo que tiene son fallas individuales severas**, y su candidato principal resultó ser una de ellas. El caso extremo es `LOC123739010`, con 7.339 de TPM basal en el paso 5 y 0,44 aquí.

De los ocho receptores que el paso 5 reportó como reproduciblemente inducidos, solo **`adam28` (36,8 TPM)** sobrevive con holgura al filtro de expresión; C3, C4, C9, `LOC106612150`, `LOC123726642` y `LOC106591402` están todos en el límite o por debajo.

---

## 5. El panel no incluye a los que más responden

Al buscar en el transcriptoma completo genes de superficie fuertemente inducidos (padj<0,01, log2FC>1,5, TPM≥10 en moribundos) aparecen **39 que el panel no contiene**. Clasificados por lo que sirven para co-folding:

**Contacto directo plausible con la superficie bacteriana (11).** Son los que de verdad interesan: reconocimiento de patrón y opsoninas, que se unen físicamente a la bacteria.

| Gen | Anotación | TPM T0 | TPM moribundos | log2FC |
|---|---|---|---|---|
| `LOC106596487` | Complemento C1q-like 2 | 186,0 | **4.527,5** | +4,09 |
| `LOC100136447` | Receptor de lectina tipo C B | 13,7 | 145,4 | +2,86 |
| `LOC106563105` | Complemento C1q-like 2 | 1,9 | 119,0 | +5,48 |
| `LOC123732929` | Receptor scavenger rico en cisteína tipo 1 | 4,0 | 109,6 | +4,32 |
| `c7b` | Componente del complemento 7b | 21,4 | 104,6 | +1,74 |
| `LOC106579454` | Receptor de transferrina 1 (otro parálogo) | 12,8 | 79,6 | +2,12 |
| `LOC106598732` | Complemento C1q-like 2 | 6,0 | 61,0 | +2,82 |
| `LOC106564107` | Proteína de adhesión vascular 1 (VCAM1) | 11,8 | 59,3 | +1,74 |
| `LOC106567480` | Inmunoglobulina de células T con dominio mucina | 2,0 | 42,1 | +3,88 |
| `tl/lrr` | Toll-like con repeticiones ricas en leucina | 2,8 | 17,1 | +2,16 |
| `LOC106566534` | Complemento C1q-like 4 | 0,02 | 12,2 | +8,67 |

`LOC106596487` llega a **4.528 TPM** en los moribundos, tres veces el receptor más abundante de todo el panel curado. **La respuesta de complemento que el paso 5 detectó es real y grande, pero la llevan genes C1q-like que el panel no tiene**, no el C3 que sí tiene. C1q se une directamente a superficies bacterianas, así que es mecanísticamente de lo más pertinente para plegar contra proteínas de superficie de *P. salmonis*.

Los otros 28 se dejan en segundo plano: 20 son receptores inmunes de señalización (seis de la superfamilia del TNF, CD200/OX-2, CD28), 6 son ligandos secretados y no receptores (IL-1β, IL-10, CCL4, CXCL11) y 2 no son de superficie. Están en el archivo por si sirven, pero no entran al set.

**Nota de coherencia:** IL-1β sube +6,10 (144 TPM en moribundos) y a la vez su receptor señuelo `il1r2` es el efecto más extremo de todo el panel (log2FC −7,05 entre resistentes y susceptibles, es decir altísimo en los que mueren). Es decir, los peces que mueren inducen masivamente la citoquina y simultáneamente el receptor que la secuestra sin señalizar.

---

## 6. Set final propuesto para co-folding

**23 receptores**: los 12 del panel con 3 o más líneas de evidencia, más los 11 de contacto directo plausible hallados fuera del panel.

### Del panel curado (12)

| Receptor | Anotación | tier-0 | TPM máx | log2FC infección | log2FC R vs S |
|---|---|---|---|---|---|
| `cd74a` | Cadena invariante del MHC II | sí | 1.511,2 | −1,66 | **+1,18** |
| `LOC106582060` | Receptor de macrófago MARCO | sí | 509,6 | −0,05 | −1,32 |
| `c1qa` | Complemento C1q cadena A | no | 210,8 | −1,03 | +0,18 |
| `tfr1a` | Receptor de transferrina 1a | sí | 129,0 | **+1,80** | −1,02 |
| `stab1` | Estabilina 1 | sí | 90,0 | +1,19 | −1,83 |
| `stab2` | Estabilina 2 | sí | 71,2 | +1,74 | −2,32 |
| `LOC106588086` | Integrina alfa-L | no | 71,4 | +1,25 | −0,89 |
| `LOC106583003` | Factor acelerador del decaimiento | sí | 52,0 | −0,29 | −0,13 |
| `adam28` | ADAM 28 | no | 36,8 | **+1,95** | −1,55 |
| `LOC106602819` | Integrina alfa-X | sí | 19,3 | +0,33 | +0,11 |
| `LOC106575134` | Integrina alfa-4 | no | 19,1 | −1,68 | +0,59 |
| `c3ar1` | Receptor de anafilatoxina C3a | sí | 14,6 | +0,57 | −1,83 |

Cuatro de estos (`LOC106582060`, `LOC106583003`, `LOC106602819`, `c3ar1`) entran por tier-0, abundancia y presencia en macrófagos, no por respuesta estadística a la infección. Se marcan como tales en el CSV.

### Hallados fuera del panel (11)

Los de la tabla de la sección 5. **Recomendación: incorporarlos al panel curado**, porque son la respuesta de superficie dominante de este tejido y quedaron fuera por construcción.

---

## 7. Limitaciones

- **n=3 por grupo.** Potencia para efectos moderados a grandes.
- **Un solo tejido y un solo momento.** Este set prioriza para el tejido secuenciado; un receptor relevante en branquia o en fase temprana puede quedar fuera. El paso 5 ya mostró que la branquia casi no responde, lo que mitiga pero no elimina el problema.
- **Los 63 excluidos lo son para este tejido**, no en absoluto. Entre ellos hay 9 del tier-0.
- **La clasificación de los 39 extra-panel es por anotación automática**, no curada como lo fue el panel del paso 2. Antes de plegarlos conviene revisarlos a mano, sobre todo los `LOC` sin símbolo.
- **No se ponderó por genogrupo**, siguiendo la conclusión del paso 5 de que la respuesta del hospedador no distingue LF-89 de EM-90. El nuevo set además es de un solo genogrupo, así que no puede testear esa diferencia.
- **Cadherina-1 e integrina alfa-6**, que el paso 5 señaló como la única diferencia de genogrupo a vigilar con réplicas, no se pueden evaluar aquí: `LOC106581763` (integrina alfa-6) está en 0,36 TPM y `LOC106587268` (cadherina-1) no tiene estadística utilizable en los contrastes contra T0.

---

## 8. Archivos

En el directorio de resultados del RNA-seq (equipo local):

| Archivo | Contenido |
|---|---|
| `cofolding_set_final.csv` | **Los 23 receptores propuestos, con toda la evidencia** |
| `cofolding_shortlist.csv` | Los 12 del panel con ≥3 líneas de evidencia |
| `cofolding_candidatos_priorizados.csv` | Los 121 expresados, con las 5 líneas de evidencia por receptor |
| `cofolding_candidatos_fuera_del_panel.csv` | Los 39 extra-panel, clasificados por utilidad para co-folding |
| `cofolding_excluidos_no_expresados.csv` | Los 63 descartados, con su TPM y el basal del paso 5 para comparar |
| `integrado_receptores_todas_fuentes.csv` | La matriz integrada completa de las tres fuentes |
