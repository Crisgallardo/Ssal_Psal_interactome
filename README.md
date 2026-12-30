# Ssal_Psal_interactome

Análisis estructural de interacciones entre proteínas de *Salmo salar* y *Piscirickettsia salmonis*,
orientado a priorizar candidatos para el desarrollo de una vacuna recombinante en salmón del Atlántico.

## Estado

🔬 **En ejecución.** Documentado en
[`docs/protocolo_computacional.md`](docs/protocolo_computacional.md):

- **Paso 1** — pangenoma de 93 ensambles de *P. salmonis*, genogrupos LF-89 y EM-90,
  surfaceome y secretoma (773 clusters, 181 core en ambos genogrupos). ✅
- **Paso 2** — 216 receptores de *S. salar* curados desde UniProt y panel tier-0 de 32. ✅
- **Filtro por expresión** de los receptores con datos del investigador (single-cell,
  bulk previos y un RNA-seq con réplicas). ✅
- **Paso 3 — co-folding** con Boltz en un clúster SLURM. ⏳ en ejecución.
- **Epítopos y lista corta de candidatos** — pendientes.

> Este repositorio contiene el método y los resultados derivados de bases de datos
> públicas. Los datos no publicados del investigador, los informes de expresión y las
> tablas de candidatos están en un repositorio privado del proyecto.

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
scripts/    código del análisis
results/    salidas (no versionadas, salvo las tablas resumen)
docs/       documentación y decisiones del proyecto
dashboard/  datos del dashboard de GitHub Pages
```

## Licencia

GPL-3.0, ver [`LICENSE`](LICENSE).
