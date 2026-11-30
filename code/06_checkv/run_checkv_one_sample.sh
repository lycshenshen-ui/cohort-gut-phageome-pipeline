#!/bin/bash
set -euo pipefail

source ${PHAGEOME_WORK_ROOT}/miniforge/etc/profile.d/conda.sh
conda activate ${PHAGEOME_WORK_ROOT}/conda_env/checkv_env

PROJECT=${PHAGEOME_WORK_ROOT}/project_phageome
SAMPLE="${SAMPLE_ID}"

IN=${PROJECT}/05_viral_detection_metaspades/full60/genomad/${SAMPLE}/contigs_summary/contigs_virus.fna
OUT=${PROJECT}/06_checkv_metaspades/full60/${SAMPLE}
DB=${PHAGEOME_WORK_ROOT}/db/checkv/checkv-db-v1.5

if [ ! -s "$IN" ]; then
    echo "ERROR: missing geNomAD viral fasta: $IN"
    exit 1
fi

if [ ! -d "$DB" ]; then
    echo "ERROR: missing CheckV DB: $DB"
    exit 1
fi

mkdir -p "$OUT"

echo "===== CheckV full60 metaSPAdes: ${SAMPLE} ====="
echo "Input: $IN"
echo "Output: $OUT"
echo "Start: $(date)"

checkv end_to_end \
  "$IN" \
  "$OUT" \
  -d "$DB" \
  -t 8

echo "Finished: $(date)"
