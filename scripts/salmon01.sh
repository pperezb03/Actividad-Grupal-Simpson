#!/usr/bin/env bash
set -euo pipefail

# Rutas (cambia REF si tu Referencia.fasta está en otro sitio)
REF="datos/TallerGrupal_Ficheros/TallerGrupal_Ficheros/Referencia.fasta"
CLEAN_DIR="datos/clean"
INDEX="results/salmon_index"
OUT_QUANT="results/salmon"

mkdir -p "$OUT_QUANT"

# 1) Indexar el transcriptoma (solo una vez)
if [ ! -d "$INDEX" ]; then
    echo "Creando índice de Salmon..."
    salmon index -t "$REF" -i "$INDEX" -k 31
fi

# 2) Cuantificar cada muestra con las lecturas limpias de fastp
for R1 in "${CLEAN_DIR}"/*_R1.clean.fastq.gz; do
    SAMPLE=$(basename "$R1" _R1.clean.fastq.gz)
    R2="${CLEAN_DIR}/${SAMPLE}_R2.clean.fastq.gz"

    echo "Cuantificando muestra: ${SAMPLE}..."

    salmon quant \
      -i "$INDEX" \
      -l A \
      -1 "$R1" \
      -2 "$R2" \
      --validateMappings \
      -p 4 \
      -o "${OUT_QUANT}/${SAMPLE}"
done

# 3) Informe MultiQC con fastp + Salmon
multiqc results/ -o results/ -n multiqc_report.html --force

echo "Terminado. Cada muestra tiene su quant.sf en ${OUT_QUANT}/<muestra>/"