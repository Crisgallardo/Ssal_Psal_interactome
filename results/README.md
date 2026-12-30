# results/

Salidas de los análisis. Los archivos pesados (FASTA, estructuras, matrices crudas, mapas
de células) no se versionan; sí se versionan las tablas resumen en CSV.

## Paso 1 — *P. salmonis*

| Archivo | Contenido |
|---|---|
| `surfaceome_psalmonis.csv` | 773 clusters de superficie y secretoma, con clase y frecuencia por genogrupo |
| `psalmonis_surfaceome_ids.csv` | IDs de las secuencias representativas de esos clusters |

## Paso 2 — receptores de *S. salar*

| Archivo | Contenido |
|---|---|
| `receptores_curados.csv` | 216 receptores curados |
| `receptores_tier0.csv` | panel tier-0 de 32 por literatura |
| `ssalar_receptores_ids.csv` | IDs de las secuencias de los receptores |

## Filtro por expresión

| Archivo | Contenido |
|---|---|
| `qc_resumen_muestras.csv` | QC de las tres muestras de single-cell |
| `mapeo_receptores_fsalsal1.csv` | equivalencia de los 216 receptores con la anotación fSalSal1 |
| `receptores_expresion.csv` | % de células que expresan cada receptor, por tipo celular |
| `paso5_log2FC_receptores.csv` | log2FC en las diez condiciones de los dos experimentos bulk previos |
| `paso5_prioridad_receptores_HK.csv` | lo mismo más abundancia basal en riñón cefálico |
| `panel_R_vs_S_colapsado.csv` | receptores del panel en el RNA-seq con réplicas, una fila por gen |
| `genogrupo_carga_final.csv` | carga de *P. salmonis* y asignación de genogrupo por muestra |
| `integrado_receptores_todas_fuentes.csv` | matriz integrada de las tres fuentes |

## Set para el co-folding

| Archivo | Contenido |
|---|---|
| `cofolding_set_final.csv` | los 23 receptores del set final, con toda su evidencia |
| `cofolding_candidatos_priorizados.csv` | los 121 expresados, con las cinco líneas de evidencia |
| `cofolding_candidatos_fuera_del_panel.csv` | los 39 inducidos que el panel no contenía |
| `cofolding_excluidos_no_expresados.csv` | los 63 descartados por no expresarse en este tejido |
