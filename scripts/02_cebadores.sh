#!/usr/bin/env bash
# Paso 2a: quita los cebadores 16S V3-V4 (341F/805R) y descarta pares sin ambos cebadores.
# Uso: 02_cebadores.sh CARPETA_FASTQ CARPETA_SALIDA
set -euo pipefail
entrada=$1; salida=$2; mkdir -p "$salida"
for s in C_TOC{1..5} TOC{1..5}; do
  cutadapt -j 4 -e 0.12 -O 15 --discard-untrimmed -m 200 \
    -g CCTACGGGNGGCWGCAG -G GACTACHVGGGTATCTAATCC \
    -o "$salida/${s}_1.fastq.gz" -p "$salida/${s}_2.fastq.gz" \
    "$entrada/${s}_1.fastq.gz" "$entrada/${s}_2.fastq.gz" --json "$salida/$s.json" > /dev/null
done
