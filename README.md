# Gut Phageome Analysis Pipeline

End-to-end analysis code for recovering, dereplicating and quantifying gut
bacteriophage genomes from paired-end shotgun metagenomes, and for testing their
association with host cardiovascular phenotypes.

This repository contains **the analysis code only**. No sequencing reads, no
sample metadata, no participant-level data and no result tables are included —
see [Data availability](#data-availability).

> **On AI-assisted development:** LLMs were used in building this pipeline, and
> [`docs/working-with-ai.md`](docs/working-with-ai.md) documents exactly where,
> what they were not trusted with, and the verification protocol that decided
> which model output survived into the code. Summary in
> [Working with AI](#working-with-ai) below.

---

## What this is

A 26-step workflow, run on an HPC cluster, covering the full path from raw FASTQ
to statistical association testing:

```
raw paired-end FASTQ
  → FASTQ audit and metadata matching
  → fastp quality control
  → Bowtie2 human-read removal
  → metaSPAdes assembly              (MEGAHIT run in parallel for comparison)
  → geNomad viral detection
  → CheckV quality assessment
  → retain Complete / High-quality / Medium-quality sequences
  → ANI95 + 85% shorter-sequence-coverage centroid clustering  → vOTUs
  → Bowtie2 read mapping back to the vOTU reference
  → id90 / id95 identity filtering, breadth and coverage matrices
  → alpha diversity  (+ sequencing-depth bias diagnostic)
  → beta diversity   (PCoA, PERMANOVA, PERMDISP; full vs. prevalence-filtered)
  → prevalence sensitivity analysis
  → candidate vOTU screening and ranking
  → age-adjusted Spearman partial correlation
  → multiple-testing and robustness analysis
```

Every step is a script that was actually executed in the study, not a
reconstruction. [`CODE_INDEX.tsv`](CODE_INDEX.tsv) maps all 26 steps to their
script, inputs and outputs.

### Design notes worth highlighting

- **Two assemblers, one primary.** metaSPAdes drives the downstream analysis;
  MEGAHIT was run as a comparative check rather than silently discarded.
- **Identity thresholds are treated as a parameter, not a default.** Abundance
  matrices are built at both 90% and 95% read identity so that conclusions can
  be checked against the mapping stringency that produced them.
- **Prevalence filtering is tested, not assumed.** Beta diversity is computed on
  both the full vOTU set and a prevalence-filtered subset, and the two are
  compared explicitly.
- **Depth is treated as a candidate confounder.** A dedicated diagnostic
  (`check_full60_alpha_depth_bias.py`) tests whether alpha-diversity differences
  track sequencing depth before any biological interpretation is made.
- **Age is adjusted for, not ignored.** The partial-correlation step exists
  specifically to separate genuine phage–phenotype associations from age
  confounding, using a residual-based Spearman partial correlation.
- **Dispersion is checked alongside location.** PERMANOVA results are reported
  with PERMDISP, so a significant group difference cannot be mistaken for a
  difference that is actually driven by unequal within-group dispersion.

---

## Working with AI

LLMs were part of how this pipeline was built. The full account —
including where they were deliberately **not** used — is in
[`docs/working-with-ai.md`](docs/working-with-ai.md). In brief:

| Problem | What AI did | What I did | Effect |
| --- | --- | --- | --- |
| Turning a research question into an executable plan | Searched the literature and drafted an ordered workflow | Executed it, found it broke on real data, and re-aimed the question three times | A credible starting plan in hours instead of weeks — but its failure modes, and the decision to abandon it, were mine |
| Four overlapping viral-identification tools with non-comparable thresholds | Produced a structured comparison of scope, threshold semantics and output formats | Re-checked every claimed difference against official docs and the original methods papers | A multi-day literature comparison became a checklist verifiable in hours; the tool choice still rested on primary sources |
| Generated code entering a pipeline that runs for hours per sample | Drafted analysis and glue code | Ran it on a subset first; verified sample counts and identifier mapping in every intermediate file | Caught silently truncated intermediates that still produced plausible downstream numbers |
| Is this research direction actually novel? | Judged a proposed direction to be open | Checked the literature myself and found it had already been done | Direction dropped; the retrieval strategy itself was rebuilt, and a novelty audit became a standing step |
| Blind spots in my own design | Named, on request, where the design is most open to challenge | Turned three of its challenges into concrete sensitivity analyses | PERMDISP reporting, the full-vs-filtered comparison and the age-adjusted analysis |

The short form: **AI widened the search space; verification against primary
sources and raw data decided what was kept.** The document separates the three
safeguards that came from adversarial review by a model from the three that came
from my own design review — keeping that distinction straight is part of the
point.

---

## Repository layout

```
code/
  01_data_audit/          FASTQ inventory, metadata ↔ FASTQ consistency check
  02_quality_control/     fastp
  03_host_removal/        Bowtie2 against the human reference
  04_assembly/            metaSPAdes (primary), MEGAHIT (comparative)
  05_viral_detection/     geNomad end-to-end
  06_checkv/              CheckV, conservative FASTA extraction
  07_votu_clustering/     ANI95 / AF85 centroid clustering
  08_mapping_abundance/   Bowtie2 mapping, identity filtering, matrix building
  09_diversity/           alpha, beta, prevalence, depth diagnostics
  10_candidate_analysis/  screening, ranking, partial correlation, robustness
  11_supporting_tools/    all-vs-all ANI calculation and centroid clustering
config/
  config.example.sh       paths and environment names — copy and edit
docs/
  workflow.md             step-by-step description of each stage
  environment.md          software and conda environments
  provenance.md           audit notes and known provenance gaps
  working-with-ai.md      where LLMs were used, and how their output was verified
CODE_INDEX.tsv            26 steps → script, input, output
```

Languages: **Bash** (cluster jobs and tool invocation), **Python** (parsing,
matrix construction, alpha diversity), **R** (beta diversity via `vegan`,
association and robustness analysis).

---

## Running it

The scripts were written for a PBS-scheduled HPC cluster with conda
environments. They read their paths from two environment variables rather than
hardcoded absolute paths:

```bash
cp config/config.example.sh config/config.sh
# edit config/config.sh to point at your own work root and project directory
source config/config.sh
```

| Variable | Meaning |
| --- | --- |
| `PHAGEOME_WORK_ROOT` | Work root holding `miniforge/`, `conda_env/`, `db/`, `Sequence/` |
| `PHAGEOME_PROJECT` | Project directory holding `00_metadata/`, stage outputs and `reports/` |

Per-sample scripts take the sample through `SAMPLE_ID`:

```bash
SAMPLE_ID=S1 bash code/05_viral_detection/run_genomad_one_sample.sh
```

Quality-control and host-removal scripts were generated per sample; `S1` is
included as the representative example, since the generated scripts share one
structure. See [`docs/workflow.md`](docs/workflow.md) for the full sequence and
[`docs/environment.md`](docs/environment.md) for the tool list.

---

## Reproducibility and provenance

Two gaps were found during an audit of the project's script directory and are
documented rather than papered over:

1. The script that first produced the conservative viral sequence set was not
   located. The retained set was verified post hoc to be exactly the
   Complete + High-quality + Medium-quality CheckV tiers.
2. The exact command that extracted representative sequences from the clustering
   output was not located. The cluster table and the representative FASTA were
   verified to contain matching counts.

[`docs/provenance.md`](docs/provenance.md) records both in full, with the
verification that was done in each case. They are listed here because a reader
assessing this pipeline should know which steps are reproducible from the code
in this repository and which were reconstructed by verification after the fact.

Absolute paths in the original scripts pointed into the execution environment on
the SQUID cluster (Osaka University, Cybermedia Center). They have been replaced
with the two configurable variables above; nothing else in the scripts was
changed.

---

## Data availability

The cohort sequencing data and participant metadata are **not** in this
repository and are not publicly redistributable. This repository is published so
that the analysis can be read, audited and reused; it is not a packaged
reproduction of the study's results.

Result tables, figures and the study's findings are withheld pending
publication. For the same reason, two scripts (steps 25 and 26) that hardcode
the identifiers of specific candidate vOTUs are not included; their methods are
described in [`code/10_candidate_analysis/WITHHELD.md`](code/10_candidate_analysis/WITHHELD.md)
and they will be added on publication. Every step up to and including candidate
selection is present.

---

## Citation

If this pipeline is useful in your work, please cite the repository (see
[`CITATION.cff`](CITATION.cff)). A manuscript describing the study is in
preparation; this section will be updated with the publication when it appears.

---

## Author

**Yuchang Liu** — PhD candidate, Graduate School of Medicine, Osaka University,
in collaboration with the National Institutes of Biomedical Innovation, Health
and Nutrition (NIBIOHN).

ORCID: [0009-0002-1078-127X](https://orcid.org/0009-0002-1078-127X)

Related first-author work:
Liu Y, Qiao F, Meng G, et al. *Analysis of the microbial community diversity in
various regions of the healthy oral cavity.* BMC Oral Health. 2024;24:978.
[doi:10.1186/s12903-024-04677-w](https://doi.org/10.1186/s12903-024-04677-w)

## License

[MIT](LICENSE) for the code in this repository. The third-party tools it invokes
(fastp, Bowtie2, metaSPAdes, MEGAHIT, geNomad, CheckV, vegan and others) carry
their own licenses.
