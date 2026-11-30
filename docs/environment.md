# Software environment

The pipeline ran on the **SQUID** cluster (Cybermedia Center, Osaka University)
under a PBS scheduler, with conda environments under `${PHAGEOME_WORK_ROOT}/conda_env/`.

## Conda environments

| Environment | Used by | Contains |
| --- | --- | --- |
| `phageome` | QC, host removal, assembly, mapping, matrices | fastp, Bowtie2, MEGAHIT, metaSPAdes, SAMtools |
| `genomad_env` | viral detection | geNomad |
| `checkv_env` | quality assessment | CheckV |
| `ani_cluster_env` | vOTU clustering | BLAST+ (`blastn`, `makeblastdb`), the MGV ANI/cluster scripts |
| `phage_test` | smoke tests on small inputs | as `phageome` |

Separate environments are used deliberately: geNomad, CheckV and the BLAST-based
clustering step have dependency sets that conflict when installed together.

## External tools

| Tool | Stage |
| --- | --- |
| fastp | read quality control |
| Bowtie2 | human-read removal; vOTU read mapping |
| MEGAHIT | comparative assembly |
| metaSPAdes (`metaspades.py`) | primary assembly |
| geNomad | viral and mobile-element detection |
| CheckV | viral genome completeness and quality |
| BLAST+ (`blastn`, `makeblastdb`) | all-vs-all alignment for ANI |
| SAMtools | BAM sorting, indexing, coverage |

## Databases

| Database | Path | Used by |
| --- | --- | --- |
| geNomad DB | `${PHAGEOME_WORK_ROOT}/db/genomad/genomad_db` | `05_viral_detection` |
| CheckV DB | set in the CheckV environment | `06_checkv` |
| Human reference index | Bowtie2 index under the work root | `03_host_removal` |

The geNomad script checks `${DB}/version.txt` and aborts if the database is
missing or incomplete, rather than silently producing empty output.

## Python

Python 3, standard library plus:

| Package | Used by |
| --- | --- |
| `numpy` | matrix construction |
| `scipy` (`scipy.stats`) | Mann–Whitney U, Kruskal–Wallis |
| `biopython` (`Bio.SeqIO`) | FASTA extraction |

## R

R with:

| Package | Used by |
| --- | --- |
| `stats` (base) | partial correlation, FDR, robustness analysis |
| `vegan` | Bray–Curtis / Jaccard distances, PCoA, PERMANOVA, PERMDISP |

The age-adjusted Spearman partial correlation is implemented directly on ranks
with base `stats` (rank-transform, regress each variable on the covariate, then
correlate the residuals) rather than pulling in an additional package, so the
method is visible in the code instead of hidden behind a wrapper.

## Versions

Exact tool versions were pinned by the conda environments on the cluster at
execution time and are not reproduced here. If you intend to re-run this
pipeline, record your own versions — results from viral detection and
completeness assessment are sensitive to both tool and database version.
