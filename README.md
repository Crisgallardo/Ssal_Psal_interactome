# Ssal_Psal_interactome

Análisis estructural de interacciones entre proteínas de *Salmo salar* y *Piscirickettsia salmonis*,
orientado a priorizar candidatos para el desarrollo de una vacuna recombinante en salmón del Atlántico.

## Estado

🔬 **En ejecución.** Documentado en
[`docs/protocolo_computacional.md`](docs/protocolo_computacional.md):

- **Paso 1** — pangenoma de 93 ensambles de *P. salmonis*, genogrupos LF-89 y EM-90,
  surfaceome y secretoma (773 clusters, 181 core en ambos genogrupos). ✅
- **Paso 2** — curación de 216 receptores de *S. salar* y panel tier-0 de 32. ✅
- **Filtro por expresión** — single-cell de riñón cefálico (49.779 células, once tipos
  celulares), dos experimentos bulk previos y un RNA-seq con réplicas (9 peces, DESeq2).
  Set final de **23 receptores**, 12 del panel y 11 hallados fuera de él. ✅
- **Paso 3 — co-folding** — paquete de entrada listo: **6.666 predicciones**
  (5.973 de tamizaje + 693 del nulo), 33 cadenas del hospedador × 181 antígenos.
  Corre en un clúster SLURM de la Universidad de Washington. ⏳ en ejecución.
- **Epítopos y lista corta de candidatos** — pendientes.

Informes: [filtrado previo al co-folding](docs/informe_filtrado_cofolding.md) ·
[RNA-seq con réplicas](docs/informe_rnaseq_hendrix.md) ·
[QC del single-cell](docs/inventario_qc_singlecell.md) ·
[expresión de receptores](docs/paso5_expresion_receptores.md).

## Dashboard

📊 https://crisgallardo.github.io/Ssal_Psal_interactome/

Página de estado generada por [`scripts/build_dashboard.py`](scripts/build_dashboard.py)
desde [`dashboard/estado.json`](dashboard/estado.json), única fuente de sus cifras. Solo
muestra resultados ya corridos; lo demás aparece como pendiente.

Estado de la publicación (revisado el 2026-12-25, 18:55 UTC):

- [x] GitHub Pages activado, con Source = GitHub Actions.
- [x] Merge del PR del dashboard
      ([#2](https://github.com/Crisgallardo/Ssal_Psal_interactome/pull/2)).
- [x] El workflow `Dashboard (GitHub Pages)` construye y publica sin errores; la URL
      muestra el dashboard.

El workflow publica en cada push a `main` que toque `dashboard/`,
`scripts/build_dashboard.py` o el propio workflow, una vez al día y a mano desde la
pestaña Actions. El repositorio se llama `Ssal_Psal_interactome`; si cambia de nombre, cambia también la URL de la página y hay que actualizar `dashboard/estado.json`, este README y `dashboard/README.md`.

## Estructura

```
data/       datos de entrada (no versionados; origen documentado en data/README.md)
scripts/    código del análisis (incluye scripts/cofolding_cluster/, el paquete SLURM)
results/    salidas (no versionadas, salvo las tablas resumen)
docs/       documentación, informes y figuras
dashboard/  datos del dashboard de GitHub Pages
```

## Licencia

GPL-3.0, ver [`LICENSE`](LICENSE).
