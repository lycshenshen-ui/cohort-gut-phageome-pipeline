#!/usr/bin/env Rscript

project <- Sys.getenv("PHAGEOME_PROJECT")
if (!nzchar(project)) stop("Set PHAGEOME_PROJECT (see config/config.example.sh)")

in_dir <- file.path(project, "reports", "beta_diversity_v3_full_vs_filtered")
out_dir <- file.path(in_dir, "summary_tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

permanova_file <- file.path(in_dir, "full60_beta_permanova_terms.tsv")
permdisp_file <- file.path(in_dir, "full60_beta_permdisp.tsv")
matrix_qc_file <- file.path(in_dir, "full60_beta_matrix_qc.tsv")
distance_file <- file.path(in_dir, "full60_beta_distance_summary.tsv")

permanova <- read.table(
  permanova_file,
  header = TRUE,
  sep = "\t",
  quote = "",
  comment.char = "",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

permdisp <- read.table(
  permdisp_file,
  header = TRUE,
  sep = "\t",
  quote = "",
  comment.char = "",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

matrix_qc <- read.table(
  matrix_qc_file,
  header = TRUE,
  sep = "\t",
  quote = "",
  comment.char = "",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

distance_summary <- read.table(
  distance_file,
  header = TRUE,
  sep = "\t",
  quote = "",
  comment.char = "",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

main_terms <- permanova[
  permanova$term %in% c("salt", "bp", "salt:bp"),
]

main_terms$R2_percent <- main_terms$R2 * 100
main_terms$significant <- ifelse(main_terms$p_value < 0.05, "yes", "no")

main_terms <- main_terms[
  order(main_terms$identity, main_terms$feature_set, main_terms$distance, main_terms$term),
]

write.table(
  main_terms,
  file = file.path(out_dir, "beta_permanova_main_terms_only.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

permdisp$significant <- ifelse(permdisp$p_value < 0.05, "yes", "no")

permdisp <- permdisp[
  order(permdisp$identity, permdisp$feature_set, permdisp$distance, permdisp$factor),
]

write.table(
  permdisp,
  file = file.path(out_dir, "beta_permdisp_clean.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

interpret <- main_terms

interpret$permanova_result <- ifelse(
  interpret$p_value < 0.05,
  "PERMANOVA significant",
  "PERMANOVA not significant"
)

interpret$effect_size_note <- ifelse(
  interpret$R2 < 0.05,
  "R2 < 5%; small effect size",
  "R2 >= 5%; check biological relevance"
)

interpret$overall_interpretation <- ifelse(
  interpret$p_value < 0.05,
  "Potential beta-diversity association; check PERMDISP before interpretation",
  "No significant beta-diversity association"
)

write.table(
  interpret[, c(
    "dataset",
    "identity",
    "feature_set",
    "distance",
    "term",
    "Df",
    "R2",
    "R2_percent",
    "F",
    "p_value",
    "significant",
    "effect_size_note",
    "overall_interpretation"
  )],
  file = file.path(out_dir, "beta_permanova_interpretation_table.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  matrix_qc,
  file = file.path(out_dir, "beta_matrix_qc_clean.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  distance_summary,
  file = file.path(out_dir, "beta_distance_summary_clean.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("main PERMANOVA rows =", nrow(main_terms), "\n")
cat("PERMDISP rows =", nrow(permdisp), "\n")
cat("matrix QC rows =", nrow(matrix_qc), "\n")
cat("distance summary rows =", nrow(distance_summary), "\n")
cat("output dir =", out_dir, "\n")
cat("Finished\n")
