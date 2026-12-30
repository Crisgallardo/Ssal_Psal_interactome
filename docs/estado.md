# Estado del proyecto

**Fase actual:** co-folding en ejecución (paso 3). Última actualización: 2026-12-30.

## Hecho
- Paso 1: pangenoma de *P. salmonis*, genogrupos y surfaceome (181 clusters core de superficie).
- Paso 2: 216 receptores curados de *S. salar* y panel tier-0 de 32.
- Filtro por expresión con tres fuentes (single-cell, dos bulk previos y un RNA-seq con
  réplicas): set final de 23 receptores.
- Paquete de entrada del co-folding: 6.666 predicciones, listo para el clúster.

## En ejecución
- Co-folding con Boltz en el clúster SLURM de la Universidad de Washington.

## Pendiente
- Umbrales de ipTM/PAE desde la distribución nula y aciertos del tamizaje.
- Epítopos B y T sobre los monómeros del surfaceome.
- Score compuesto y lista corta de 8 a 15 antígenos.

## Decisiones tomadas
- Repositorio público bajo licencia GPL-3.0.
- Co-folding en clúster SLURM y no en Modal: con 6.666 predicciones Modal consumiría el
  tope de 900 USD completo.
- Un MSA por proteína y no por par; recorte de los receptores a su ectodominio.
- Ninguna abundancia se interpreta sobre un universo cerrado de genes, siempre contra el
  transcriptoma completo.
