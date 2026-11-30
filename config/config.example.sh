#!/bin/bash
# Copy to config/config.sh and edit for your environment, then `source` it
# before running any script in code/.
#
#   cp config/config.example.sh config/config.sh
#   $EDITOR config/config.sh
#   source config/config.sh
#
# config/config.sh is git-ignored, so your real paths never leave your machine.

# ---------------------------------------------------------------------------
# Work root. Expected to contain:
#   miniforge/        conda installation (miniforge/etc/profile.d/conda.sh)
#   conda_env/        named environments, see docs/environment.md
#   db/genomad/       geNomad database
#   Sequence/         raw paired-end FASTQ, named <SAMPLE>_R1.fq.gz / _R2.fq.gz
# ---------------------------------------------------------------------------
export PHAGEOME_WORK_ROOT="/path/to/work_root"

# ---------------------------------------------------------------------------
# Project root. Stage outputs are written here:
#   00_metadata/                      analysis metadata
#   04_assembly_metaspades/           assemblies
#   05_viral_detection_metaspades/    geNomad output
#   08_abundance_metaspades/          coverage and abundance matrices
#   reports/                          analysis tables
# ---------------------------------------------------------------------------
export PHAGEOME_PROJECT="${PHAGEOME_WORK_ROOT}/project_phageome"

# ---------------------------------------------------------------------------
# Per-sample scripts read the sample identifier from SAMPLE_ID, e.g.
#   SAMPLE_ID=S1 bash code/05_viral_detection/run_genomad_one_sample.sh
# Leave unset here; set it per invocation or in your job array.
# ---------------------------------------------------------------------------
