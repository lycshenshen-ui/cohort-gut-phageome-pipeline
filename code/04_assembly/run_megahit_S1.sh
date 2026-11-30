#!/bin/bash
set -euo pipefail

cd ${PHAGEOME_WORK_ROOT}/project_phageome

source ${PHAGEOME_WORK_ROOT}/miniforge/etc/profile.d/conda.sh
conda activate ${PHAGEOME_WORK_ROOT}/conda_env/phageome

ID="S1"

R1="03_host_removed/full60/${ID}_nonhuman_R1.fq.gz"
R2="03_host_removed/full60/${ID}_nonhuman_R2.fq.gz"
OUTDIR="04_assembly/full60/${ID}_megahit"

echo "[$(date)] Running MEGAHIT for ${ID}"

if [[ ! -s "${R1}" || ! -s "${R2}" ]]; then
  echo "ERROR: Missing host-removed FASTQ for ${ID}" >&2
  exit 1
fi

if [[ -s "${OUTDIR}/final.contigs.fa" ]]; then
  echo "SKIP: ${ID} final.contigs.fa already exists"
  exit 0
fi

rm -rf "${OUTDIR}"

megahit \
  -1 "${R1}" \
  -2 "${R2}" \
  -o "${OUTDIR}" \
  -t 8

echo "[$(date)] Finished MEGAHIT for ${ID}"
