#!/bin/bash
set -euo pipefail

cd ${PHAGEOME_WORK_ROOT}/project_phageome

source ${PHAGEOME_WORK_ROOT}/miniforge/etc/profile.d/conda.sh
conda activate ${PHAGEOME_WORK_ROOT}/conda_env/phageome

BOWTIE2="${PHAGEOME_WORK_ROOT}/conda_env/phageome/bin/bowtie2"
HUMAN_INDEX="${PHAGEOME_WORK_ROOT}/db/human_genome/hg_39"

INDIR="02_qc/full60"
OUTDIR="03_host_removed/full60"
LOGDIR="99_logs/full60/host_removed"

mkdir -p "${OUTDIR}" "${LOGDIR}"

ID="S1"

echo "[$(date)] Running host removal for ${ID}"

R1="${INDIR}/${ID}_R1.fastp.fq.gz"
R2="${INDIR}/${ID}_R2.fastp.fq.gz"

if [[ ! -s "${R1}" || ! -s "${R2}" ]]; then
  echo "ERROR: Missing input FASTQ for ${ID}" >&2
  exit 1
fi

"${BOWTIE2}" \
  -x "${HUMAN_INDEX}" \
  -1 "${R1}" \
  -2 "${R2}" \
  --very-sensitive \
  -p 4 \
  --un-conc-gz "${OUTDIR}/${ID}_nonhuman_R%.fq.gz" \
  -S /dev/null \
  > "${LOGDIR}/${ID}.host_removal.log" 2>&1

echo "[$(date)] Finished host removal for ${ID}"
