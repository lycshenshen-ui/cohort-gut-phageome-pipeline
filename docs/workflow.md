# Workflow

Generated from [`CODE_INDEX.tsv`](../CODE_INDEX.tsv); the table there is the
authoritative mapping of step to script. Steps are numbered in execution order.

## 01 — Data audit

`code/01_data_audit/`

### Step 01 — FASTQ audit

- **Script:** [`code/01_data_audit/make_fastq_audit_safe.py`](../code/01_data_audit/make_fastq_audit_safe.py)
- **Input:** FASTQ file list
- **Output:** sample_fastq_audit.tsv
- **Status:** Actual executed script

### Step 02 — Metadata-FASTQ matching

- **Script:** [`code/01_data_audit/check_metadata_fastq_match.py`](../code/01_data_audit/check_metadata_fastq_match.py)
- **Input:** metadata_raw.tsv + sample_fastq_audit.tsv
- **Output:** metadata_fastq_match.tsv
- **Status:** Actual executed script

## 02 — Quality control

`code/02_quality_control/`

### Step 03 — Read quality control

- **Script:** [`code/02_quality_control/run_fastp_S1.sh`](../code/02_quality_control/run_fastp_S1.sh)
- **Input:** Raw paired-end FASTQ
- **Output:** fastp-cleaned FASTQ + HTML/JSON reports
- **Status:** Representative sample-specific executed script

## 03 — Host removal

`code/03_host_removal/`

### Step 04 — Human-read removal

- **Script:** [`code/03_host_removal/run_host_removed_S1.sh`](../code/03_host_removal/run_host_removed_S1.sh)
- **Input:** fastp-cleaned paired-end FASTQ
- **Output:** non-human paired-end FASTQ
- **Status:** Representative sample-specific executed script

## 04 — Assembly

`code/04_assembly/`

### Step 05 — Preliminary MEGAHIT assembly

- **Script:** [`code/04_assembly/run_megahit_S1.sh`](../code/04_assembly/run_megahit_S1.sh)
- **Input:** non-human paired-end FASTQ
- **Output:** MEGAHIT final contigs
- **Status:** Preliminary/comparative workflow

### Step 06 — Primary metaSPAdes assembly

- **Script:** [`code/04_assembly/run_metaspades_one_sample.sh`](../code/04_assembly/run_metaspades_one_sample.sh)
- **Input:** non-human paired-end FASTQ
- **Output:** metaSPAdes contigs.fasta
- **Status:** Primary assembly workflow

## 05 — Viral detection

`code/05_viral_detection/`

### Step 07 — Viral sequence detection

- **Script:** [`code/05_viral_detection/run_genomad_one_sample.sh`](../code/05_viral_detection/run_genomad_one_sample.sh)
- **Input:** metaSPAdes contigs
- **Output:** geNomAD viral FASTA and result directory
- **Status:** Actual executed script

## 06 — Quality assessment

`code/06_checkv/`

### Step 08 — CheckV quality assessment

- **Script:** [`code/06_checkv/run_checkv_one_sample.sh`](../code/06_checkv/run_checkv_one_sample.sh)
- **Input:** geNomAD viral FASTA
- **Output:** CheckV result directory
- **Status:** Actual executed script

### Step 09 — Conservative viral FASTA extraction

- **Script:** [`code/06_checkv/extract_full60_conservative_fasta.py`](../code/06_checkv/extract_full60_conservative_fasta.py)
- **Input:** filtered CheckV table + per-sample viral FASTA
- **Output:** 3,132-sequence conservative viral FASTA
- **Status:** Actual executed script

## 07 — vOTU clustering

`code/07_votu_clustering/`

### Step 10 — ANI95/coverage85 vOTU clustering

- **Script:** [`code/07_votu_clustering/run_full60_ani95_af85.sh`](../code/07_votu_clustering/run_full60_ani95_af85.sh)
- **Input:** 3,132 viral sequences
- **Output:** 2,143-cluster table
- **Status:** Actual executed script

## 11 — Supporting tools

`code/11_supporting_tools/`

### Step 11 — ANI calculation

- **Script:** [`code/11_supporting_tools/blastani.py`](../code/11_supporting_tools/blastani.py)
- **Input:** all-vs-all BLAST output
- **Output:** ANI and alignment coverage table
- **Status:** Supporting tool called by clustering workflow

### Step 12 — Centroid clustering

- **Script:** [`code/11_supporting_tools/cluster.py`](../code/11_supporting_tools/cluster.py)
- **Input:** FASTA + ANI/coverage table
- **Output:** centroid cluster table
- **Status:** Supporting tool called by clustering workflow

## 08 — Mapping and abundance

`code/08_mapping_abundance/`

### Step 13 — vOTU read mapping

- **Script:** [`code/08_mapping_abundance/run_full60_votu_mapping_one_sample.sh`](../code/08_mapping_abundance/run_full60_votu_mapping_one_sample.sh)
- **Input:** non-human reads + 2,143-vOTU Bowtie2 index
- **Output:** sorted BAM + raw coverage
- **Status:** Actual executed script

### Step 14 — id90/id95 identity filtering

- **Script:** [`code/08_mapping_abundance/run_full60_identity_coverage_one_sample.sh`](../code/08_mapping_abundance/run_full60_identity_coverage_one_sample.sh)
- **Input:** mapped BAM
- **Output:** id90 and id95 coverage tables
- **Status:** Actual executed script

### Step 15 — Matrix construction

- **Script:** [`code/08_mapping_abundance/build_full60_identity_matrices.py`](../code/08_mapping_abundance/build_full60_identity_matrices.py)
- **Input:** 60-sample id90/id95 coverage tables
- **Output:** 12 vOTU matrices + QC summaries
- **Status:** Actual executed script

## 09 — Diversity

`code/09_diversity/`

### Step 16 — vOTU prevalence summary

- **Script:** [`code/09_diversity/summarize_full60_votu_prevalence.py`](../code/09_diversity/summarize_full60_votu_prevalence.py)
- **Input:** breadth75 presence matrices
- **Output:** prevalence tables and threshold summaries
- **Status:** Actual executed script

### Step 17 — Prevalence20 matrix export

- **Script:** [`code/09_diversity/export_prevalence20_filtered_matrices.py`](../code/09_diversity/export_prevalence20_filtered_matrices.py)
- **Input:** prevalence20 vOTU IDs + full matrices
- **Output:** filtered prevalence20 matrices
- **Status:** Actual executed script

### Step 18 — Alpha diversity

- **Script:** [`code/09_diversity/calc_full60_alpha_diversity_tests.py`](../code/09_diversity/calc_full60_alpha_diversity_tests.py)
- **Input:** presence_breadth75 + numreads matrices + metadata
- **Output:** alpha diversity values, summaries, and tests
- **Status:** Actual executed script

### Step 19 — Alpha-depth diagnostic

- **Script:** [`code/09_diversity/check_full60_alpha_depth_bias.py`](../code/09_diversity/check_full60_alpha_depth_bias.py)
- **Input:** alpha diversity + depth metrics
- **Output:** depth-diagnostic tables
- **Status:** Actual executed script

### Step 20 — Beta diversity

- **Script:** [`code/09_diversity/run_full60_beta_diversity_vegan_v3_full_vs_filtered.R`](../code/09_diversity/run_full60_beta_diversity_vegan_v3_full_vs_filtered.R)
- **Input:** full2143 and prevalence20 matrices + metadata
- **Output:** PCoA coordinates, PERMANOVA, order check, PERMDISP
- **Status:** Actual executed script

### Step 21 — PCoA plotting

- **Script:** [`code/09_diversity/plot_full60_beta_pcoa_from_coordinates.R`](../code/09_diversity/plot_full60_beta_pcoa_from_coordinates.R)
- **Input:** PCoA coordinates
- **Output:** PCoA figures
- **Status:** Separate plotting script

### Step 22 — Beta-result summarization

- **Script:** [`code/09_diversity/summarize_full60_beta_diversity_results.R`](../code/09_diversity/summarize_full60_beta_diversity_results.R)
- **Input:** beta-diversity result tables
- **Output:** summary outputs
- **Status:** Actual retained analysis script

## 10 — Candidate analysis

`code/10_candidate_analysis/`

### Step 23 — Presence-based vOTU screening

- **Script:** [`code/10_candidate_analysis/run_full60_votu_presence_screening_v1.R`](../code/10_candidate_analysis/run_full60_votu_presence_screening_v1.R)
- **Input:** id90/id95 breadth75 presence matrices + metadata
- **Output:** presence-screening tables
- **Status:** Actual executed script

### Step 24 — Candidate follow-up and ranking

- **Script:** [`code/10_candidate_analysis/run_full60_votu_candidate_followup_v1_1.R`](../code/10_candidate_analysis/run_full60_votu_candidate_followup_v1_1.R)
- **Input:** presence + numreads matrices + metadata
- **Output:** abundance/phenotype associations + candidate ranking
- **Status:** Actual executed script

### Step 25 — Age-adjusted partial correlation

- **Script:** withheld pending publication (see [`code/10_candidate_analysis/WITHHELD.md`](../code/10_candidate_analysis/WITHHELD.md))
- **Input:** numreads matrices + metadata
- **Output:** age-adjusted partial-correlation tables
- **Status:** Withheld pending publication (hardcodes candidate vOTU IDs); see code/10_candidate_analysis/WITHHELD.md

### Step 26 — Lead-candidate statistical robustness

- **Script:** withheld pending publication (see [`code/10_candidate_analysis/WITHHELD.md`](../code/10_candidate_analysis/WITHHELD.md))
- **Input:** continuous associations + age-adjusted results + metadata
- **Output:** multiple-FDR and candidate robustness tables
- **Status:** Withheld pending publication; filename redacted (contains candidate vOTU ID)
