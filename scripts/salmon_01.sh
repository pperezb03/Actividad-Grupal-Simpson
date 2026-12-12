#!/usr/bin/env bash
set -euo pipefail  # Detiene el script si ocurre algún error o variable vacía

# ==============================================================================
# 1. CONFIGURACIÓN DE RUTAS Y PARÁMETROS
# ==============================================================================
REF_FASTA="datos/TallerGrupal_Ficheros/Referencia.fasta"
CLEAN_DIR="datos/clean"
INDEX_DIR="indice_salmon"
OUT_DIR="results/salmon"
THREADS=4

mkdir -p "$INDEX_DIR" "$OUT_DIR"

# ==============================================================================
# 2. FASE 1: INDEXADO DEL TRANSCRIPTOMA DE REFERENCIA
# ==============================================================================
# Construye un índice hash sobre los transcritos para acelerar el mapeo
echo "[1/3] Indexando transcriptoma de referencia..."
salmon index \
  -t "$REF_FASTA" \
  -i "$INDEX_DIR" \
  -k 31 \
  -p "$THREADS"

# ==============================================================================
# 3. FASE 2: PSEUDOALINEAMIENTO Y CUANTIFICACIÓN (PAIRED-END)
# ==============================================================================
echo "[2/3] Cuantificando muestras..."
for R1 in "${CLEAN_DIR}"/*_R1.clean.fastq.gz; do
    SAMPLE=$(basename "$R1" _R1.clean.fastq.gz)
    R2="${CLEAN_DIR}/${SAMPLE}_R2.clean.fastq.gz"

    echo "  -> Procesando muestra: ${SAMPLE}"

    salmon quant \
      -i "$INDEX_DIR" \
      -l A \
      -1 "$R1" \
      -2 "$R2" \
      --validateMappings \
      --gcBias \
      -p "$THREADS" \
      -o "${OUT_DIR}/${SAMPLE}"
done

# ==============================================================================
# 4. FASE 3: RESUMEN DE MÉTRICAS DE MAPEO CON MULTIQC
# ==============================================================================
echo "[3/3] Generando resumen de tasas de mapeo con MultiQC..."
multiqc "$OUT_DIR" -o "$OUT_DIR" -n multiqc_salmon.html --force

echo "Proceso completado. Archivos quant.sf disponibles en ${OUT_DIR}/"