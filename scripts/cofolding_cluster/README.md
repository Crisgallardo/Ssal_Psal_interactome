# Co-folding *Salmo salar* x *Piscirickettsia salmonis* — paquete de entrada para clúster

Generado el 2026-12-29. Pensado para que alguien que no conoce el proyecto pueda
correrlo de principio a fin. Todo lo que hay que editar está marcado con
`CAMBIAR_` en `scripts/04_boltz_array.sbatch`.

> **Nota del repositorio:** aquí se versionan el procedimiento, los scripts, las tablas
> de cadenas y pares y diez YAML de ejemplo. Las secuencias FASTA (`secuencias/*.faa`) y
> los YAML completos no se versionan por tamaño; se regeneran con
> [`construir_paquete.py`](construir_paquete.py).

## 1. Qué es esto

Tamizaje de interacción proteína–proteína por co-plegamiento (Boltz) entre:

* **Lado hospedador**: 33 cadenas derivadas de 23 receptores de salmón del Atlántico
  (*Salmo salar*) seleccionados por expresión en riñón cefálico durante infección
  por *P. salmonis*. 12 vienen de un panel curado de receptores inmunes y de
  adhesión; 11 se encontraron en el transcriptoma fuera de ese panel.
* **Lado patógeno**: 181 proteínas de superficie de *P. salmonis* presentes en ≥95 % de
  los genomas de los dos genogrupos chilenos (LF-89 y EM-90). Son los
  representantes de clúster del pangenoma de 93 ensambles RefSeq, clasificados
  como superficie con TMbed (OMP = barril de membrana externa,
  SEC = secretada/periplásmica, MPS = membrana con péptido señal).
* **Señuelos negativos**: 21 proteínas para construir la distribución nula de
  ipTM/PAE, sin la cual los valores de ipTM del tamizaje no se pueden interpretar.

Total: **6666 predicciones** (5973 de tamizaje + 693 negativas),
sobre **235 cadenas únicas**.

## 2. Las dos decisiones de diseño que condicionan los archivos

**(a) Un MSA por proteína, no por par.** Calcular el MSA por par significaría
13332 búsquedas; por proteína son 235. Los YAML de Boltz apuntan a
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

Tamaño de los pares: mediana 750 tokens, máximo 2018,
207 pares por encima de 1.200. Con eso, 40 GB de VRAM alcanzan; si la GPU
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

**Dos variantes de entorno.** `scripts/04_boltz_array.sbatch` acepta
`ENTORNO=modulo` (Boltz ya instalado, se carga con `module load $MODULOS`,
por defecto `cuda/12.4 boltz`) o `ENTORNO=venv` (entorno propio en
`$VENV_BOLTZ`, por defecto `~/venv-boltz`). Sin la variable prueba el modulo
primero y cae al venv; si no encuentra `boltz` en el PATH, aborta con un
mensaje claro en vez de dejar tareas en blanco. Ejemplos:

```bash
sbatch --export=ALL,ENTORNO=modulo,MODULOS="cuda/12.4 boltz/2.1" scripts/04_boltz_array.sbatch
sbatch --export=ALL,ENTORNO=venv,VENV_BOLTZ=/gscratch/USUARIO/venv-boltz scripts/04_boltz_array.sbatch
```

Si la GPU tiene menos de 40 GB, agregar `TOKENS_MAX=1200` al `--export` para
que el array salte los pares que no caben (quedan registrados en el log y se
pueden correr aparte en un nodo mas grande).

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
  espera entre consultas. 235 consultas tardan unas 2–4 h y necesitan salida a
  internet desde el nodo donde corra. Es un servicio compartido: no paralelizar.

**SignalP 6 (opcional pero recomendado).** Ver la sección 6.

**Disco.** Los MSA pesan ~2–5 GB. Las estructuras, ~0,5–2 MB por par en mmCIF:
contar **10–15 GB** para los 6666 pares. Los YAML son ~15 MB.

## 5. Cómo se interpreta el resultado

`scripts/05_recolectar.py` arma `resultados_cofolding.csv` con ipTM, pTM, pLDDT
del complejo y el iPDE por par, y calcula los percentiles de ipTM sobre los
693 pares negativos. **El umbral se toma de ahí, no de un valor de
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

Cada señuelo se cruza con las 33 cadenas del hospedador, de modo que el nulo
es específico de cada receptor y no uno global.

## 6. Limitaciones que hay que tener presentes

**Péptido señal del patógeno: sin resolver del todo.** Las 181 proteínas de
*P. salmonis* se entregan **completas** en `secuencias/psal_chains_full.faa`.
Solo 25 tienen sitio de corte anotado en UniProt; para el resto la columna
`sp_referencia` de `tablas/psal_chains.csv` trae una heurística tipo von Heijne
que, contra las 25 anotadas, acierta dentro de ±2 aa en 13 de 22 casos y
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
  host_chains.faa        33 cadenas del hospedador, ya recortadas
  psal_chains_full.faa   181 proteínas de superficie de P. salmonis, completas
  psal_chains.faa        <- lo crea scripts/01_recortar_sp.py
  negativos.faa          21 señuelos
tablas/
  host_chains.csv        procedencia, topología, coordenadas del fragmento, dominios
  psal_chains.csv        clase TMbed, producto, sitio de corte de referencia y su fuente
  negativos.csv          tipo de control de cada señuelo
  pares.tsv              6666 pares: pair_id, chain_a, chain_b, conjunto, tokens
scripts/                 01 a 05, en orden de ejecución
yaml_ejemplos/           10 YAML ya armados, para ver el formato y probar la instalación
```

Las cabeceras de los FASTA llevan la procedencia de cada secuencia: accesión
de RefSeq o UniProt, rango del fragmento sobre la proteína completa, largo y
topología.

## 8. Contacto

Proyecto de Cristian Gallardo, Universidad de Concepción.
