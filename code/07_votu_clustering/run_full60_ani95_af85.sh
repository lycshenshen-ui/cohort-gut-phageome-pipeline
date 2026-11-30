#!/bin/bash
set -euo pipefail

source ${PHAGEOME_WORK_ROOT}/miniforge/etc/profile.d/conda.sh
conda activate ${PHAGEOME_WORK_ROOT}/conda_env/ani_cluster_env

PROJECT=${PHAGEOME_WORK_ROOT}/project_phageome

INPUT=${PROJECT}/07_votu_metaspades/full60_conservative/full60_conservative_mediumplus.fna

OUTDIR=${PROJECT}/07_votu_metaspades/full60_conservative/ani95_af85
TOOLS=${PROJECT}/tools/MGV_ani_cluster

DB=${OUTDIR}/mediumplus_blastdb
BLAST_OUT=${OUTDIR}/mediumplus_all_vs_all.blast.tsv
ANI_OUT=${OUTDIR}/mediumplus_ani.tsv
CLUSTER_OUT=${OUTDIR}/mediumplus_ani95_af85_clusters.tsv

mkdir -p "${OUTDIR}"

echo "===== Full60 ANI95/AF85 clustering ====="
echo "Start: $(date)"
echo "Input: ${INPUT}"

if [[ ! -s "${INPUT}" ]]; then
    echo "ERROR: input FASTA missing or empty: ${INPUT}" >&2
    exit 1
fi

INPUT_COUNT=$(grep -c '^>' "${INPUT}")
echo "Input sequences: ${INPUT_COUNT}"

if [[ "${INPUT_COUNT}" -ne 3132 ]]; then
    echo "ERROR: expected 3132 input sequences, found ${INPUT_COUNT}" >&2
    exit 1
fi

echo "===== Step 1: makeblastdb ====="
makeblastdb \
    -in "${INPUT}" \
    -dbtype nucl \
    -out "${DB}"

echo "===== Step 2: all-vs-all BLASTn ====="
blastn \
    -query "${INPUT}" \
    -db "${DB}" \
    -out "${BLAST_OUT}" \
    -outfmt '6 std qlen slen' \
    -max_target_seqs 25000 \
    -perc_identity 90 \
    -num_threads 16

if [[ ! -s "${BLAST_OUT}" ]]; then
    echo "ERROR: BLAST output missing or empty" >&2
    exit 1
fi

echo "BLAST lines: $(wc -l < "${BLAST_OUT}")"

echo "===== Step 3: calculate ANI and AF ====="
python "${TOOLS}/blastani.py" \
    -i "${BLAST_OUT}" \
    -o "${ANI_OUT}"

if [[ ! -s "${ANI_OUT}" ]]; then
    echo "ERROR: ANI output missing or empty" >&2
    exit 1
fi

echo "ANI pairs: $(( $(wc -l < "${ANI_OUT}") - 1 ))"

echo "===== Step 4: centroid clustering ====="
python "${TOOLS}/cluster.py" \
    --fna "${INPUT}" \
    --ani "${ANI_OUT}" \
    --out "${CLUSTER_OUT}" \
    --min_ani 95 \
    --min_qcov 0 \
    --min_tcov 85

if [[ ! -s "${CLUSTER_OUT}" ]]; then
    echo "ERROR: cluster output missing or empty" >&2
    exit 1
fi

CLUSTER_COUNT=$(wc -l < "${CLUSTER_OUT}")
echo "Clusters: ${CLUSTER_COUNT}"

echo "===== Finished ====="
echo "End: $(date)"
