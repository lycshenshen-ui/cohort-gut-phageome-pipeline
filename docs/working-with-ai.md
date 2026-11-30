# Working with AI on this pipeline

Large language models were part of how this pipeline was built. This document
records **where** they were used, **what they were not trusted with**, where
they were **wrong**, and the verification protocol that decided which model
output survived into the code.

It is here because the interesting question is not whether a researcher uses AI
— most now do — but whether they can tell a correct answer from a plausible one,
and whether they notice when a plan that looked right has stopped working.

Every case below is from this project.

---

## What actually happened: an AI-designed workflow meeting real data

The honest account is more useful than a list of successes, so it goes first.

**The starting point.** I used AI to search the published literature and draft a
workflow for the question *do gut bacteriophages relate to blood pressure*. The
draft was reasonable: it reflected what the field does, the stages were in a
sensible order, and the tool choices were defensible. On paper it looked
finished.

**What contact with the data did to it.** The workflow did not survive
execution. It required continuous human correction, and the corrections were not
cosmetic:

- **Sample identifiers did not match between sources.** Metadata and FASTQ
  inventories disagreed. This is why step 02 of
  [`CODE_INDEX.tsv`](../CODE_INDEX.tsv) is a metadata ↔ FASTQ consistency check
  that runs *before* anything else — it exists because the problem was found the
  hard way, not because the literature-derived plan anticipated it.
- **The planned analysis returned nothing.** The grouped comparison produced no
  clear differences and no convincing positives. A workflow that is correctly
  specified and correctly executed can still be aimed at the wrong question, and
  no amount of further polishing inside it will reveal that.

**Three redirections, each a decision the plan could not make.** The question was
re-aimed rather than re-tuned:

1. from screening for disease-associated phages,
2. to genotype- and ORF-level characterisation of individual candidate phages,
3. to the current work: building a comprehensive phage genome and gene catalogue
   over the cohort's shotgun metagenomes — cataloguing the candidate viral
   sequences and representative vOTUs with quality, taxonomy, predicted bacterial
   hosts and novelty against existing gut phage databases; predicting and
   annotating their genes into a non-redundant catalogue that preserves each
   gene's link to its source sequence; summarising functional composition
   including the fraction of unknown-function genes; and producing per-sample
   abundance and cross-sample detection for both phages and gene families.

**The point.** AI produced a plausible, literature-grounded plan in a fraction of
the time it would have taken me — and the plan was wrong in ways that only
appeared on contact with the data. The work that mattered was noticing it had
stopped working and deciding what to do instead. That judgement is not in the
code; it is the reason the code looks the way it does.

This is also the honest reason the repository contains a provenance audit
([`provenance.md`](provenance.md)) rather than a clean linear narrative. The
project changed direction three times. The audit documents what was actually
run, including two steps whose original scripts could not be located.

---

## The short version

| Problem | What AI did | What I did | Effect |
| --- | --- | --- | --- |
| Turning a research question into an executable plan | Searched the literature and drafted an ordered workflow | Executed it, found it broke on real data, and re-aimed the question three times | A credible starting plan in hours instead of weeks — but the plan's failure modes, and the decision to abandon it, were mine |
| Four overlapping viral-identification tools with non-comparable thresholds | Produced a structured comparison of scope, threshold semantics and output formats | Re-checked every claimed difference against official docs and the original methods papers | A multi-day literature comparison became a checklist verifiable in hours; the tool choice still rested on primary sources |
| Generated code entering a pipeline that runs for hours per sample | Drafted analysis and glue code | Ran it on a subset first; verified sample counts and identifier mapping in every intermediate file | Caught silently truncated intermediates that still produced plausible-looking downstream numbers |
| Is this research direction actually novel? | Judged a proposed direction to be open | Checked the literature myself and found it had already been done | Direction dropped; **the retrieval strategy itself was rebuilt**, and a novelty audit became a standing step rather than an assumption |
| Blind spots in my own design | Named, on request, where the design is most open to challenge | Turned three of its challenges into concrete sensitivity analyses | PERMDISP reporting, the full-vs-filtered comparison and the age-adjusted analysis in this repository |

---

## Where AI was used

**1. Literature search and first-draft workflow design.** Described above. Fast,
plausible, and ultimately superseded — which is the normal and acceptable
outcome for a first draft, provided someone is checking.

**2. Comparing tools before committing to one.** geNomad, VirSorter2, VIBRANT
and CheckV overlap in what they claim to do but differ in scope, in what their
score thresholds actually mean, and in output format. Reading four methods
papers to extract those differences is slow, repetitive work where it is easy to
miss a detail. I had AI produce the comparison as a table, then verified each
cell against the official documentation and the original paper before writing a
line of pipeline code.

This is the clearest case of AI removing genuinely low-value effort: it did not
make the decision, it made the decision *checkable in a reasonable time*.

**3. Drafting and reviewing code, in both directions.** AI drafted analysis and
glue code; I also used it as a reviewer on code I had written, asking it to find
cases I had not handled. Review is run **in multiple rounds and cross-checked**
— a second pass over the same code, and a separate pass asking a different
question, surface different problems, and agreement between passes is not
treated as confirmation.

**4. Adversarial review of my own design.** The most valuable use: asking
specifically *where is this analysis most open to attack?* Three of its
challenges became code; see below.

**5. Resolving contradictions in results.** When gene-level signals disagreed
with genome-level detection rates, I had AI lay out the competing explanations
and the evidence each would predict — then decided from the raw data myself.
Used this way the model generates the hypothesis space; it does not choose
within it.

---

## A case where AI was wrong, and what changed because of it

AI assessed a proposed research direction as open and worth pursuing. I checked
the literature before committing to it and found the work had already been
published.

What matters is the second-order response. The useful conclusion was not "the
model was wrong about this direction" — it was **"my retrieval was not good
enough to catch it, and neither was the model's."** So I rebuilt the search
strategy: broader and better-constructed queries, and a deliberate novelty check
against existing databases and literature as a standing step before a direction
is adopted, rather than an assumption carried along inside it.

The novelty assessment against existing gut phage databases in the current
catalogue work is a direct descendant of that correction.

---

## Where AI was not used

Stating this matters as much as the rest.

- **Final parameter choices.** The thresholds in this pipeline (ANI 95 / AF 85,
  read identity 90 and 95, breadth 75, prevalence 20) were set from the
  literature and from the data, and are justifiable without reference to any
  model output.
- **Statistical interpretation.** Interpreting a model's output is the human's
  job — you do not ask a model to interpret itself. No association in this study
  is reported on the strength of a model's reading of it.
- **What counts as a real finding.** The decision that a signal survives
  correction, replication and sensitivity analysis is mine.
- **The decision to change direction.** Three times, and not once because a
  model suggested it.

---

## The verification protocol

Applied to model output before it was allowed to affect the analysis:

1. **Name the source.** Any factual claim must come with a specific, checkable
   source. "It is standard practice to…" is not a source.
2. **Check the source says it.** Authors, year and conclusion verified against
   the original before the claim enters the analysis record; anything that
   cannot be traced is dropped. A real paper cited for a claim it does not make
   is the most common failure and the hardest to notice.
3. **Check the parameter against its own documentation.** Tool defaults and
   threshold semantics are verified against official docs and the methods paper,
   never against the model's recollection of them.
4. **Run it small first.** Generated code runs on a subset before it runs on the
   cohort. Sample counts and identifier mapping are checked in every
   intermediate file — a pipeline that silently drops samples produces results
   that look fine.
5. **Check the model specification against the study design.** Variables,
   covariates and the unit of analysis are confirmed to match what the design
   calls for.
6. **Assume the statistical interpretation is wrong until it survives.** FDR
   correction, permutation testing, leave-one-out and cohort-effect evaluation
   are applied before any result is believed.
7. **Re-check novelty before adopting a direction**, against databases and
   literature, rather than inheriting the assumption from whoever proposed it.

---

## Failure modes I catch repeatedly

| Failure mode | How it shows up here |
| --- | --- |
| **A plausible plan aimed at the wrong question** | A literature-grounded workflow that executes correctly and returns nothing informative |
| **Invalid biological assumption** | Treating viral contig *detection rate* as if it were abundance; assuming host assignment from a prophage signal is deterministic |
| **Methodological error** | A threshold applied outside the range the tool was validated for, carried over from a different study design |
| **Confounding presented as signal** | An association that is actually sequencing depth, cohort membership, or age |
| **Multiple-testing optimism** | A result quoted at its uncorrected p-value, or FDR applied to a conveniently narrow family |
| **Causal language from cross-sectional data** | Direction of effect asserted where the design cannot support it |
| **Silent reproducibility failure** | A truncated or partially written intermediate file that still yields plausible downstream numbers |
| **Unverified novelty** | A direction assumed to be open because no one checked |
| **Unverifiable citation** | A plausible-looking reference that does not exist, or exists but does not support the claim |

---

## What adversarial review produced in this repository

Three safeguards in this pipeline exist because the design was interrogated
before its results were trusted:

| Challenge raised | What it became |
| --- | --- |
| "Is the beta-diversity result an artefact of rare-taxon noise?" | [`run_full60_beta_diversity_vegan_v3_full_vs_filtered.R`](../code/09_diversity/run_full60_beta_diversity_vegan_v3_full_vs_filtered.R) — full and prevalence-filtered vOTU sets computed and compared explicitly |
| "Could a significant PERMANOVA be unequal dispersion rather than a location shift?" | PERMDISP reported alongside every PERMANOVA |
| "How much of the phage–phenotype association is just age?" | A dedicated age-adjusted partial-correlation step (step 25; see [`WITHHELD.md`](../code/10_candidate_analysis/WITHHELD.md)) |

Three further safeguards came from **my own design review, not from model
prompting**, and the distinction is worth keeping straight:

| Safeguard | Why |
| --- | --- |
| [`check_full60_alpha_depth_bias.py`](../code/09_diversity/check_full60_alpha_depth_bias.py) | Alpha diversity tracks sequencing depth before it tracks biology; the diagnostic runs before any interpretation |
| Abundance matrices at both 90% and 95% read identity | A conclusion that changes with mapping stringency is a conclusion about mapping stringency |
| MEGAHIT run alongside metaSPAdes | If the assembler drives the result, that needs to be visible rather than assumed away |

---

## Why this is relevant beyond this project

Evaluating AI output on scientific tasks is the same activity as the above with
the subject changed: read a generated analysis and decide whether its
assumptions are biologically valid, whether its statistics are applied
correctly, whether its citations exist and support what they are cited for,
whether its code does what it claims — and be able to say *which* of those
failed and why, not merely that the answer feels wrong.

The hardest version of that judgement is the one at the top of this document:
recognising that a technically correct piece of work is aimed at the wrong
question. A model will not raise that objection about its own output, and it is
the failure that costs the most time when nobody catches it.

The pipeline in this repository is the output. This document is the method.
