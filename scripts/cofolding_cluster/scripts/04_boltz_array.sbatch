#!/usr/bin/env bash
#SBATCH --job-name=boltz-psal
#SBATCH --account=CAMBIAR_CUENTA
#SBATCH --partition=CAMBIAR_PARTICION_GPU
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --array=1-6666%20
#SBATCH --output=logs/boltz_%A_%a.out
#SBATCH --error=logs/boltz_%A_%a.err
#
# PLANTILLA GENERICA DE SLURM. Ajustar account, partition, --gpus, --mem,
# --time y el %N de concurrencia a la politica del cluster antes de enviar.
# %20 limita a 20 tareas simultaneas; subirlo si la cola lo permite.
#
# Cada tarea del array hace UN par. Con 6.666 pares y ~100 s por par en una
# A100, 20 tareas en paralelo terminan en unas 9-10 h de reloj.
# Para agrupar varios pares por tarea, usar PARES_POR_TAREA (abajo) y bajar
# el rango del array a ceil(6666/PARES_POR_TAREA).

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")/..}"
mkdir -p logs resultados

PARES_POR_TAREA=${PARES_POR_TAREA:-1}
MUESTRAS=${MUESTRAS:-1}                  # --diffusion_samples
PASOS=${PASOS:-200}                      # --sampling_steps

# ---- entorno: dos variantes, se elige con ENTORNO=modulo|venv ---------------
# ENTORNO=modulo : Boltz ya instalado en el cluster, se carga por modules
# ENTORNO=venv   : entorno propio en $VENV_BOLTZ (ver seccion 4 del README)
# auto (por defecto): usa el modulo si existe `module`, si no el venv, y si
# tampoco, asume que `boltz` ya esta en el PATH.
ENTORNO=${ENTORNO:-auto}
MODULOS=${MODULOS:-"cuda/12.4 boltz"}
VENV_BOLTZ=${VENV_BOLTZ:-$HOME/venv-boltz}

cargar_modulo() {
  # shellcheck disable=SC1091
  [ -f /etc/profile.d/modules.sh ] && source /etc/profile.d/modules.sh
  [ -f /etc/profile.d/lmod.sh ]    && source /etc/profile.d/lmod.sh
  # shellcheck disable=SC2086
  module load $MODULOS
}
cargar_venv() {
  # shellcheck disable=SC1091
  source "$VENV_BOLTZ/bin/activate"
}

case "$ENTORNO" in
  modulo) cargar_modulo ;;
  venv)   cargar_venv ;;
  auto)
    if command -v module >/dev/null 2>&1 && cargar_modulo 2>/dev/null; then
      echo "entorno: modulos ($MODULOS)"
    elif [ -f "$VENV_BOLTZ/bin/activate" ]; then
      cargar_venv; echo "entorno: venv $VENV_BOLTZ"
    else
      echo "entorno: ninguno cargado, se usa el boltz del PATH"
    fi ;;
  *) echo "ENTORNO desconocido: $ENTORNO (modulo|venv|auto)" >&2; exit 2 ;;
esac
command -v boltz >/dev/null 2>&1 || { echo "boltz no esta en el PATH" >&2; exit 2; }
# -----------------------------------------------------------------------------

# Saltar pares mas grandes que lo que entra en la GPU. Con 40 GB de VRAM,
# TOKENS_MAX=2200 deja pasar todo; con 24 GB, bajarlo a ~1200.
TOKENS_MAX=${TOKENS_MAX:-100000}

export BOLTZ_CACHE="${BOLTZ_CACHE:-$HOME/.boltz}"   # pesos del modelo, compartidos

PARES=tablas/pares.tsv
I=${SLURM_ARRAY_TASK_ID:-1}
INI=$(( (I-1)*PARES_POR_TAREA + 1 ))
FIN=$(( I*PARES_POR_TAREA ))

for n in $(seq "$INI" "$FIN"); do
  LINEA=$(( n + 1 ))                      # +1 por la cabecera
  read -r PAIR CA CB CONJ TOK < <(awk -v l="$LINEA" 'NR==l{print $1,$2,$3,$4,$5}' "$PARES")
  [ -z "${PAIR:-}" ] && continue
  Y="yaml/$CONJ/$PAIR.yaml"
  if [ ! -f "$Y" ]; then python3 scripts/03_make_yaml.py "$n" "$n"; fi
  D="resultados/$CONJ/$PAIR"
  # boltz escribe en $D/boltz_results_<nombre>/predictions/<nombre>/
  if compgen -G "$D/*/predictions/*/confidence_*_model_0.json" > /dev/null; then
    echo "ya hecho: $PAIR"; continue
  fi
  mkdir -p "$D"
  if [ "${TOK:-0}" -gt "$TOKENS_MAX" ]; then
    echo "saltado por tamano: $PAIR ($TOK > $TOKENS_MAX tokens)"; continue
  fi
  echo "== $PAIR  ($CA + $CB, $TOK tokens)"
  srun --ntasks=1 boltz predict "$Y" \
      --out_dir "$D" \
      --cache "$BOLTZ_CACHE" \
      --diffusion_samples "$MUESTRAS" \
      --sampling_steps "$PASOS" \
      --seed "$((n % 1000))" \
      --output_format mmcif \
      --num_workers "${SLURM_CPUS_PER_TASK:-8}" \
      --accelerator gpu
done
