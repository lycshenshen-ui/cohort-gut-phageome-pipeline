#!/bin/bash
set -euo pipefail

source ${PHAGEOME_WORK_ROOT}/miniforge/etc/profile.d/conda.sh
conda activate ${PHAGEOME_WORK_ROOT}/conda_env/phage_test

PROJECT=${PHAGEOME_WORK_ROOT}/project_phageome

IN=${PROJECT}/03_host_removed/full60
OUT=${PROJECT}/04_assembly_metaspades/full60

SAMPLE="${SAMPLE_ID}"

R1=${IN}/${SAMPLE}_nonhuman_R1.fq.gz
R2=${IN}/${SAMPLE}_nonhuman_R2.fq.gz
SAMPLE_OUT=${OUT}/${SAMPLE}_metaspades

echo "===== Running metaSPAdes for ${SAMPLE} ====="
echo "Start time: $(date)"
echo "R1: ${R1}"
echo "R2: ${R2}"
echo "OUT: ${SAMPLE_OUT}"

if [ ! -s "$R1" ]; then
    echo "ERROR: missing R1 for ${SAMPLE}: $R1"
    exit 1
fi

if [ ! -s "$R2" ]; then
    echo "ERROR: missing R2 for ${SAMPLE}: $R2"
    exit 1
fi

if [ -s "${SAMPLE_OUT}/contigs.fasta" ]; then
    echo "SKIP: ${SAMPLE} metaSPAdes contigs.fasta already exists"
    exit 0
fi

rm -rf "$SAMPLE_OUT"

metaspades.py \
    -1 "$R1" \
    -2 "$R2" \
    -o "$SAMPLE_OUT" \
    -t 8 \
    -m 64

echo "Finished ${SAMPLE}: $(date)"
