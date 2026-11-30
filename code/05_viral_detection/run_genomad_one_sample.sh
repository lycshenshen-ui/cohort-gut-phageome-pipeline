#!/bin/bash
set -euo pipefail

source ${PHAGEOME_WORK_ROOT}/miniforge/etc/profile.d/conda.sh
conda activate ${PHAGEOME_WORK_ROOT}/conda_env/genomad_env

PROJECT=${PHAGEOME_WORK_ROOT}/project_phageome
SAMPLE="${SAMPLE_ID}"

IN=${PROJECT}/04_assembly_metaspades/full60/${SAMPLE}_metaspades/contigs.fasta
OUT=${PROJECT}/05_viral_detection_metaspades/full60/genomad/${SAMPLE}
DB=${PHAGEOME_WORK_ROOT}/db/genomad/genomad_db

if [ ! -s "$IN" ]; then
    echo "ERROR: missing input contigs: $IN"
    exit 1
fi

if [ ! -s "$DB/version.txt" ]; then
    echo "ERROR: invalid geNomAD DB: $DB"
    exit 1
fi

mkdir -p "$OUT"

echo "===== geNomAD full60 metaSPAdes: ${SAMPLE} ====="
echo "Input contigs: $IN"
echo "Output: $OUT"
echo "Note: geNomAD detects viral and plasmid-like mobile genetic element sequences."
echo "This first full60 analysis will primarily use the viral/phageome output."
echo "Start: $(date)"

genomad end-to-end \
  --cleanup \
  -t 8 \
  "$IN" \
  "$OUT" \
  "$DB"

echo "Finished: $(date)"
