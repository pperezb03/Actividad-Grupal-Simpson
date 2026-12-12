#!/usr/bin/env bash
set -euo pipefail

FASTQ_DIR="datos/TallerGrupal_Ficheros/Fastqs"
OUT_CLEAN="datos/clean"
OUT_REPORT="results/fastp"

mkdir -p "$OUT_CLEAN" "$OUT_REPORT"

for R1 in "${FASTQ_DIR}"/*_R1.fastq.gz; do
    SAMPLE=$(basename "$R1" _R1.fastq.gz)
    R2="${FASTQ_DIR}/${SAMPLE}_R2.fastq.gz"

    echo "Procesando muestra: ${SAMPLE}..."

    fastp \
      -i "$R1" \
      -I "$R2" \
      -o "${OUT_CLEAN}/${SAMPLE}_R1.clean.fastq.gz" \
      -O "${OUT_CLEAN}/${SAMPLE}_R2.clean.fastq.gz" \
      --detect_adapter_for_pe \
      --qualified_quality_phred 20 \
      --length_required 50 \
      --thread 4 \
      --html "${OUT_REPORT}/${SAMPLE}_fastp.html" \
      --json "${OUT_REPORT}/${SAMPLE}_fastp.json"
done

multiqc "$OUT_REPORT" -o "$OUT_REPORT" -n multiqc_fastp_resumen.html --force

echo "Proceso terminado. Revisa los informes en ${OUT_REPORT}/"