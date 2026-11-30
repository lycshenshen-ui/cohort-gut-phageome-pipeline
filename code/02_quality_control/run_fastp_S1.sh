#!/bin/bash
set -euo pipefail

source ${PHAGEOME_WORK_ROOT}/miniforge/etc/profile.d/conda.sh
conda activate ${PHAGEOME_WORK_ROOT}/conda_env/phageome

cd ${PHAGEOME_WORK_ROOT}/project_phageome

echo "===== fastp S1 ====="
echo "Start: $(date)"

fastp \
  -i ${PHAGEOME_WORK_ROOT}/Sequence/S1_R1.fq.gz \
  -I ${PHAGEOME_WORK_ROOT}/Sequence/S1_R2.fq.gz \
  -o 02_qc/full60/S1_R1.fastp.fq.gz \
  -O 02_qc/full60/S1_R2.fastp.fq.gz \
  -h 02_qc/full60/S1.fastp.html \
  -j 02_qc/full60/S1.fastp.json \
  -w 4

echo "Finish: $(date)"
