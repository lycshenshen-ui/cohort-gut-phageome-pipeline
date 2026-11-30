#!/bin/bash
set -euo pipefail

source ${PHAGEOME_WORK_ROOT}/miniforge/etc/profile.d/conda.sh
conda activate ${PHAGEOME_WORK_ROOT}/conda_env/phageome

PROJECT=${PHAGEOME_WORK_ROOT}/project_phageome
SAMPLE="${SAMPLE_ID}"

R1=${PROJECT}/03_host_removed/full60/${SAMPLE}_nonhuman_R1.fq.gz
R2=${PROJECT}/03_host_removed/full60/${SAMPLE}_nonhuman_R2.fq.gz

INDEX=${PROJECT}/08_abundance_metaspades/full60_conservative/reference/votu2143

OUTDIR=${PROJECT}/08_abundance_metaspades/full60_conservative
BAM=${OUTDIR}/bam/${SAMPLE}.votu2143.sorted.bam
COV=${OUTDIR}/coverage_raw/${SAMPLE}.coverage.tsv
LOG=${PROJECT}/99_logs/full60_metaspades/abundance/mapping/${SAMPLE}.bowtie2.log

mkdir -p \
  "${OUTDIR}/bam" \
  "${OUTDIR}/coverage_raw" \
  "$(dirname "${LOG}")"

echo "===== Full60 vOTU mapping: ${SAMPLE} ====="
echo "Start: $(date)"
echo "R1: ${R1}"
echo "R2: ${R2}"
echo "Index: ${INDEX}"

if [[ ! -s "${R1}" ]]; then
    echo "ERROR: missing R1: ${R1}" >&2
    exit 1
fi

if [[ ! -s "${R2}" ]]; then
    echo "ERROR: missing R2: ${R2}" >&2
    exit 1
fi

if [[ ! -s "${INDEX}.1.bt2" ]]; then
    echo "ERROR: Bowtie2 index missing: ${INDEX}" >&2
    exit 1
fi

if [[ -s "${BAM}" && -s "${BAM}.bai" && -s "${COV}" ]]; then
    echo "SKIP: complete outputs already exist for ${SAMPLE}"
    exit 0
fi

rm -f "${BAM}" "${BAM}.bai" "${COV}"

bowtie2 \
  --very-sensitive \
  -x "${INDEX}" \
  -1 "${R1}" \
  -2 "${R2}" \
  -p 8 \
  2> "${LOG}" \
| samtools view -b -F 4 - \
| samtools sort -@ 4 -o "${BAM}" -

samtools index "${BAM}"

if ! samtools quickcheck "${BAM}"; then
    echo "ERROR: BAM quickcheck failed: ${BAM}" >&2
    exit 1
fi

samtools coverage "${BAM}" > "${COV}"

echo "Mapped alignments: $(samtools view -c "${BAM}")"
echo "Coverage rows: $(( $(wc -l < "${COV}") - 1 ))"
echo "BAM: ${BAM}"
echo "Coverage: ${COV}"
echo "Finished: $(date)"
