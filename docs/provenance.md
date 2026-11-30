# Provenance and audit notes

The scripts in this repository were collected by auditing the project directory
on the cluster after the analysis had been run, rather than being written as a
packaged workflow up front. This document records what that audit found,
including what it could not account for.

## Scope of the audit

Every script in `code/` was located in the project's script directory and
corresponds to a step that was actually executed. `CODE_INDEX.tsv` marks each
one: "Actual executed script", "Representative sample-specific executed script",
"Preliminary/comparative workflow", or "Supporting tool".

## Known gaps

Two intermediate steps could not be traced to a surviving script.

### 1. Conservative viral sequence set

The script that first generated the conservative viral sequence table was not
found in the project's script directory.

**Verification performed.** The retained set was checked against the CheckV
output and confirmed to correspond exactly to the Complete + High-quality +
Medium-quality tiers, containing 3,132 sequences. The selection rule is
therefore known and reproducible from the CheckV table, even though the original
invocation is not preserved.
`code/06_checkv/extract_full60_conservative_fasta.py` performs the FASTA
extraction from that filtered table.

### 2. Representative vOTU sequence extraction

The command that extracted the representative sequences from the clustering
output was not found.

**Verification performed.** The cluster table and the representative FASTA were
confirmed to contain matching counts (2,143 centroid IDs and 2,143 sequences).
The clustering step itself is fully reproducible from
`code/07_votu_clustering/run_full60_ani95_af85.sh` together with the supporting
tools in `code/11_supporting_tools/`; only the extraction of centroid sequences
from the resulting table is unscripted.

## Sample-specific scripts

Quality control (`02_quality_control`) and host removal (`03_host_removal`) were
run from per-sample scripts generated for every sample in the cohort. One
representative script (`S1`) is included for each, because the generated scripts
differ only in the sample identifier and file paths. The per-sample set is not
reproduced here as it would add no information.

## Assembly

Both MEGAHIT and metaSPAdes were run. **metaSPAdes assemblies drive all
downstream viral analysis**; MEGAHIT was a comparative check. Both scripts are
included so that the comparison is visible rather than implied.

## Path handling

The original scripts used absolute paths into the execution environment on the
SQUID cluster, including the account's work directory. For publication these
were replaced with two environment variables, `PHAGEOME_WORK_ROOT` and
`PHAGEOME_PROJECT` (see `config/config.example.sh`). Directory and file names
that identified the cohort were generalised at the same time, so a few paths in
the scripts differ in name from the originals.

These are the only modifications made to the code: **no logic, parameter,
threshold or statistical choice was changed.**

## Scripts withheld pending publication

Steps 25 and 26 hardcode the identifiers of specific
candidate vOTUs. Those identifiers are unpublished results, so the two scripts
are held back until the study is published; their methods are documented in
`code/10_candidate_analysis/WITHHELD.md`. This is a publication-timing decision,
not a provenance gap — both scripts exist and were executed.

## What is not here

Raw reads, assemblies, viral sequence sets, abundance matrices, participant
metadata, result tables and figures are not included in this repository. The
code can be read and audited without them, but the study cannot be re-run from
this repository alone.
