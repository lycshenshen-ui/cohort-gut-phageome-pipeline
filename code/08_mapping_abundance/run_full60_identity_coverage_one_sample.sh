#!/bin/bash
set -euo pipefail

source ${PHAGEOME_WORK_ROOT}/miniforge/etc/profile.d/conda.sh
conda activate ${PHAGEOME_WORK_ROOT}/conda_env/phageome

PROJECT=${PHAGEOME_WORK_ROOT}/project_phageome
SAMPLE="${SAMPLE_ID}"

BASE=${PROJECT}/08_abundance_metaspades/full60_conservative
BAM=${BASE}/bam/${SAMPLE}.votu2143.sorted.bam

OUT90=${BASE}/coverage_id90/${SAMPLE}.coverage.tsv
OUT95=${BASE}/coverage_id95/${SAMPLE}.coverage.tsv

TMPDIR=${BASE}/tmp_identity
TMP90=${TMPDIR}/${SAMPLE}.id90.sorted.bam
TMP95=${TMPDIR}/${SAMPLE}.id95.sorted.bam

mkdir -p \
  "${BASE}/coverage_id90" \
  "${BASE}/coverage_id95" \
  "${TMPDIR}"

if [[ ! -s "${BAM}" ]]; then
    echo "ERROR: missing BAM: ${BAM}" >&2
    exit 1
fi

echo "===== Identity-filtered coverage: ${SAMPLE} ====="
echo "Start: $(date)"

filter_identity () {
    local max_error_rate="$1"
    local tmp_bam="$2"
    local output_tsv="$3"

    samtools view -h -F 2308 "${BAM}" \
    | awk -v max_error_rate="${max_error_rate}" '
      BEGIN {OFS="\t"}

      /^@/ {
          print
          next
      }

      {
          nm = -1

          for (i = 12; i <= NF; i++) {
              if ($i ~ /^NM:i:/) {
                  split($i, a, ":")
                  nm = a[3]
                  break
              }
          }

          if (nm < 0) next

          cigar = $6
          aligned_length = 0
          number = ""

          for (j = 1; j <= length(cigar); j++) {
              ch = substr(cigar, j, 1)

              if (ch ~ /[0-9]/) {
                  number = number ch
              } else {
                  n = number + 0

                  if (ch == "M" || ch == "I" || ch == "D" || ch == "=" || ch == "X") {
                      aligned_length += n
                  }

                  number = ""
              }
          }

          if (aligned_length > 0 && nm / aligned_length <= max_error_rate) {
              print
          }
      }
    ' \
    | samtools view -b - \
    | samtools sort -@ 4 -o "${tmp_bam}" -

    samtools index "${tmp_bam}"
    samtools quickcheck "${tmp_bam}"
    samtools coverage "${tmp_bam}" > "${output_tsv}"
}

filter_identity 0.10 "${TMP90}" "${OUT90}"
filter_identity 0.05 "${TMP95}" "${OUT95}"

RAW_COUNT=$(samtools view -c "${BAM}")
ID90_COUNT=$(samtools view -c "${TMP90}")
ID95_COUNT=$(samtools view -c "${TMP95}")

ROWS90=$(( $(wc -l < "${OUT90}") - 1 ))
ROWS95=$(( $(wc -l < "${OUT95}") - 1 ))

echo "raw alignments: ${RAW_COUNT}"
echo "id90 alignments: ${ID90_COUNT}"
echo "id95 alignments: ${ID95_COUNT}"
echo "id90 coverage rows: ${ROWS90}"
echo "id95 coverage rows: ${ROWS95}"

if [[ "${ID90_COUNT}" -gt "${RAW_COUNT}" ]]; then
    echo "ERROR: id90 count exceeds raw count" >&2
    exit 1
fi

if [[ "${ID95_COUNT}" -gt "${ID90_COUNT}" ]]; then
    echo "ERROR: id95 count exceeds id90 count" >&2
    exit 1
fi

if [[ "${ROWS90}" -ne 2143 || "${ROWS95}" -ne 2143 ]]; then
    echo "ERROR: coverage row count is not 2143" >&2
    exit 1
fi

rm -f \
  "${TMP90}" "${TMP90}.bai" \
  "${TMP95}" "${TMP95}.bai"

echo "Finished: $(date)"
