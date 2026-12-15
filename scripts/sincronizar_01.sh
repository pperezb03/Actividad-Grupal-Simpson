#!/usr/bin/env bash
# Sincroniza R1 y R2 por nombre de lectura en las 5 muestras seleccionadas:
# Obeso 1 (Abraham, Homer) y Normopeso (Bart, Lisa, Maggie).
# Ejecutar desde ~/Act2Grupal/Actividad-Grupal-Simpson: bash scripts/sincronizar_01.sh

set -euo pipefail

ENTRADA="datos/TallerGrupal_Ficheros/Fastqs"
SALIDA="datos/paired"
mkdir -p "$SALIDA"

contar() {
  echo $(( $(gunzip -c "$1" | wc -l) / 4 ))
}

nombres() {
  gunzip -c "$1" | sed -n '1~4p' | sed 's#/[12]$##'
}

for MUESTRA in AbrahamSimpson HomerSimpson BartSimpson LisaSimpson MaggieSimpson; do

  for R in 1 2; do
    gunzip -c "${ENTRADA}/${MUESTRA}_R${R}.fastq.gz" \
      | paste - - - - \
      | grep -E "^[^[:space:]]+/${R}[[:space:]]" \
      | LC_ALL=C sort -k1,1 \
      | tr '\t' '\n' \
      | gzip > "${SALIDA}/${MUESTRA}_R${R}.fastq.gz"
  done

  R1="${SALIDA}/${MUESTRA}_R1.fastq.gz"
  R2="${SALIDA}/${MUESTRA}_R2.fastq.gz"

  if cmp -s <(nombres "$R1") <(nombres "$R2"); then
    ANTES=$(contar "${ENTRADA}/${MUESTRA}_R1.fastq.gz")
    DESPUES=$(contar "$R1")
    echo "${MUESTRA}: ${ANTES} -> ${DESPUES} pares, todos coinciden"
  else
    echo "ERROR: ${MUESTRA} sigue mal emparejada" >&2
    exit 1
  fi
done

echo "Terminado. Ficheros sincronizados en ${SALIDA}/"
