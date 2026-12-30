# Expresión de los receptores de *Salmo salar* durante la infección por *Piscirickettsia salmonis*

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

![Receptores con mayor respuesta](figuras/paso5_top_respuesta.png)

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

![Panel tier-0](figuras/paso5_tier0.png)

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

![Comparación de genogrupos](figuras/paso5_genogrupos.png)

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

La tabla `results/paso5_prioridad_receptores_HK.csv` ordena los 214 por abundancia basal en el riñón cefálico y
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

- `results/paso5_log2FC_receptores.csv` — los 214 receptores con el log2 del cambio en las diez condiciones.
- `results/paso5_prioridad_receptores_HK.csv` — lo mismo más la abundancia basal en riñón cefálico y la respuesta media por experimento.
- `docs/figuras/paso5_tier0.png`, `paso5_top_respuesta.png`, `paso5_genogrupos.png` — las tres figuras de arriba.
