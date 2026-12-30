#!/usr/bin/env bash
# Paso 2: un MSA por PROTEINA (no por par). 235 cadenas unicas en total.
# Salida: msa/<chain_id>.a3m
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p msa logs

cat secuencias/host_chains.faa secuencias/psal_chains.faa secuencias/negativos.faa > msa/todas.faa
N=$(grep -c '^>' msa/todas.faa)
echo "Cadenas unicas a alinear: $N"

if command -v colabfold_search >/dev/null 2>&1 && [ -n "${COLABFOLD_DB:-}" ]; then
  # --- Via A: bases de datos locales de ColabFold (lo preferible en un cluster)
  echo "Via A: colabfold_search contra \$COLABFOLD_DB"
  colabfold_search --threads "${SLURM_CPUS_PER_TASK:-16}" \
      --db1 uniref30_2302_db --db3 colabfold_envdb_202108_db \
      --use-env 1 --use-templates 0 \
      msa/todas.faa "$COLABFOLD_DB" msa/raw
  # colabfold_search nombra los a3m por indice (0.a3m, 1.a3m...); renombrar al chain_id
  python3 scripts/_renombrar_a3m.py msa/todas.faa msa/raw msa
else
  # --- Via B: servidor publico MMseqs2 de ColabFold (requiere salida a internet)
  echo "Via B: api.colabfold.com (una consulta por cadena, con espera)"
  python3 scripts/02b_msa_api.py msa/todas.faa msa
fi

echo "a3m generados: $(ls msa/*.a3m 2>/dev/null | wc -l) de $N"
