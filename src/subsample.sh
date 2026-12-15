#!/usr/bin/env bash
# Submuestreo pareado reproducible para curvas de profundidad (Fase 4).
# Uso: bash src/subsample.sh R1.fastq.gz R2.fastq.gz SALIDA_PREFIJO [THREADS_PIGZ]
set -euo pipefail

if [ "$#" -lt 3 ]; then
  echo "Uso: $0 <R1.fastq.gz> <R2.fastq.gz> <SALIDA_PREFIJO> [THREADS_PIGZ]" >&2
  exit 1
fi

R1="$1"
R2="$2"
OUT="$3"
THREADS="${4:-4}"

if ! command -v seqtk >/dev/null 2>&1; then
  echo "Error: 'seqtk' no esta instalado en PATH." >&2
  exit 1
fi

COMPRESS_CMD="gzip -c"
if command -v pigz >/dev/null 2>&1; then
  COMPRESS_CMD="pigz -p ${THREADS} -c"
fi

mkdir -p "$(dirname "$OUT")"

# Nombres sin puntos (p10 = 10 %) para que ARGs-OAP no confunda la fraccion con la extension
for pct in 10 25 50 75; do
  frac=$(awk -v p="$pct" 'BEGIN{printf "%.2f", p/100}')
  for seed in 11 22 33; do
    out1="${OUT}_p${pct}_s${seed}_1.fastq.gz"
    out2="${OUT}_p${pct}_s${seed}_2.fastq.gz"
    if [ -s "$out1" ] && [ -s "$out2" ]; then
      echo "[skip] Ya existe: ${out1} y ${out2}"
      continue
    fi
    echo "[run] ${pct}% seed=${seed} -> ${OUT}_p${pct}_s${seed}_{1,2}.fastq.gz"
    # Misma semilla en R1 y R2 garantiza pares sincronizados
    seqtk sample -s"${seed}" "$R1" "$frac" | eval "$COMPRESS_CMD" > "$out1.tmp"
    seqtk sample -s"${seed}" "$R2" "$frac" | eval "$COMPRESS_CMD" > "$out2.tmp"
    mv "$out1.tmp" "$out1"; mv "$out2.tmp" "$out2"
  done
done

echo "Submuestreo completado para ${OUT}."
