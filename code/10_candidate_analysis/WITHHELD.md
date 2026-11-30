# Two scripts withheld pending publication

Steps 25 and 26 of [`CODE_INDEX.tsv`](../../CODE_INDEX.tsv) are not included in
this repository:

| Step | Script | Analysis |
| --- | --- | --- |
| 25 | `run_full60_partial_corr_ageadjusted_v1.R` | age-adjusted Spearman partial correlation |
| 26 | *(filename redacted — it contains the candidate's identifier)* | multiple-testing and robustness analysis |

Both scripts hardcode the identifiers of specific candidate vOTUs, which are
unpublished results of the study. The **methods** are described in
[`docs/workflow.md`](../../docs/workflow.md) and summarised below; the scripts
themselves will be added when the study is published.

## What they do

**Step 25 — age-adjusted partial correlation.** Rank-transforms each vOTU
abundance and each phenotype, regresses both on rank-transformed age, and
correlates the residuals. This is a Spearman partial correlation implemented
directly on ranks with base `stats`, so no additional package is required and
the method is visible in the code rather than hidden behind a wrapper. Its
purpose is to establish how much of any observed vOTU–phenotype association is
explained by age confounding.

**Step 26 — robustness analysis.** Takes the candidate carried forward from the
screening steps and asks whether it survives scrutiny: FDR correction applied at
several different family definitions (all tests, phenotype family, BP family),
comparison of the unadjusted and age-adjusted estimates, and a check of the
candidate's behaviour across every phenotype rather than only the one that first
flagged it.

The steps that produce the candidates — presence-based screening (step 23) and
candidate follow-up and ranking (step 24) — **are** included, so the path up to
candidate selection can be read and audited in full.
