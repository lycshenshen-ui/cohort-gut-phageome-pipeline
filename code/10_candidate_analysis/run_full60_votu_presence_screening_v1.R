suppressPackageStartupMessages({
  library(stats)
})

project <- Sys.getenv("PHAGEOME_PROJECT")
if (!nzchar(project)) stop("Set PHAGEOME_PROJECT (see config/config.example.sh)")

meta_path <- file.path(project, "00_metadata", "full60_analysis_metadata_with_factors.tsv")

matrix_dir <- file.path(
  project,
  "08_abundance_metaspades",
  "full60_conservative",
  "matrices_identity"
)

out_dir <- file.path(project, "reports", "votu_presence_screening")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

datasets <- list(
  id90_full2143 = file.path(matrix_dir, "id90_presence_breadth75_matrix.tsv"),
  id95_full2143 = file.path(matrix_dir, "id95_presence_breadth75_matrix.tsv")
)

read_presence_matrix <- function(path) {
  tab <- read.table(
    path,
    header = TRUE,
    sep = "\t",
    quote = "",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if (colnames(tab)[1] != "votu_id") {
    stop("First column must be votu_id: ", path)
  }

  votu_ids <- tab[[1]]
  mat <- as.matrix(tab[, -1, drop = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- votu_ids

  # vOTU x sample -> sample x vOTU
  sample_mat <- t(mat)

  # force binary
  sample_mat[sample_mat > 0] <- 1
  sample_mat[sample_mat <= 0] <- 0

  return(sample_mat)
}

binary_fisher_one_votu <- function(x, group, group_a, group_b, comparison_name) {
  keep <- group %in% c(group_a, group_b)
  x2 <- x[keep]
  g2 <- droplevels(factor(group[keep], levels = c(group_a, group_b)))

  present_a <- sum(x2[g2 == group_a] == 1, na.rm = TRUE)
  absent_a  <- sum(x2[g2 == group_a] == 0, na.rm = TRUE)
  present_b <- sum(x2[g2 == group_b] == 1, na.rm = TRUE)
  absent_b  <- sum(x2[g2 == group_b] == 0, na.rm = TRUE)

  n_a <- present_a + absent_a
  n_b <- present_b + absent_b

  prev_a <- ifelse(n_a > 0, present_a / n_a, NA_real_)
  prev_b <- ifelse(n_b > 0, present_b / n_b, NA_real_)
  prev_diff <- prev_a - prev_b

  tab <- matrix(
    c(present_a, absent_a, present_b, absent_b),
    nrow = 2,
    byrow = TRUE
  )
  rownames(tab) <- c(group_a, group_b)
  colnames(tab) <- c("present", "absent")

  if (sum(tab[, "present"]) == 0 || sum(tab[, "absent"]) == 0) {
    p_value <- 1
    odds_ratio <- NA_real_
  } else {
    ft <- fisher.test(tab)
    p_value <- ft$p.value
    odds_ratio <- unname(ft$estimate)
  }

  data.frame(
    comparison = comparison_name,
    group_a = group_a,
    group_b = group_b,
    n_a = n_a,
    n_b = n_b,
    present_a = present_a,
    present_b = present_b,
    prevalence_a = prev_a,
    prevalence_b = prev_b,
    prevalence_diff = prev_diff,
    abs_prevalence_diff = abs(prev_diff),
    odds_ratio = odds_ratio,
    p_value = p_value,
    stringsAsFactors = FALSE
  )
}

four_group_fisher_one_votu <- function(x, group, comparison_name = "four_group") {
  g <- factor(group)
  tab <- table(g, factor(x, levels = c(0, 1)))
  colnames(tab) <- c("absent", "present")

  prev <- tapply(x, g, function(z) mean(z == 1, na.rm = TRUE))
  n_by_group <- as.integer(table(g))
  present_by_group <- as.integer(tapply(x, g, function(z) sum(z == 1, na.rm = TRUE)))

  if (sum(tab[, "present"]) == 0 || sum(tab[, "absent"]) == 0) {
    p_value <- 1
  } else {
    ft <- fisher.test(tab)
    p_value <- ft$p.value
  }

  max_group <- names(prev)[which.max(prev)]
  min_group <- names(prev)[which.min(prev)]

  data.frame(
    comparison = comparison_name,
    group_a = max_group,
    group_b = min_group,
    n_a = n_by_group[which.max(prev)],
    n_b = n_by_group[which.min(prev)],
    present_a = present_by_group[which.max(prev)],
    present_b = present_by_group[which.min(prev)],
    prevalence_a = max(prev, na.rm = TRUE),
    prevalence_b = min(prev, na.rm = TRUE),
    prevalence_diff = max(prev, na.rm = TRUE) - min(prev, na.rm = TRUE),
    abs_prevalence_diff = max(prev, na.rm = TRUE) - min(prev, na.rm = TRUE),
    odds_ratio = NA_real_,
    p_value = p_value,
    stringsAsFactors = FALSE
  )
}

meta <- read.table(
  meta_path,
  header = TRUE,
  sep = "\t",
  quote = "",
  comment.char = "",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_cols <- c("sample_id", "four_group", "salt", "bp")
missing_cols <- setdiff(required_cols, colnames(meta))
if (length(missing_cols) > 0) {
  stop("Metadata missing columns: ", paste(missing_cols, collapse = ", "))
}

all_results <- list()

for (dataset_name in names(datasets)) {
  cat("Processing", dataset_name, "\n")

  mat <- read_presence_matrix(datasets[[dataset_name]])
  sample_ids <- rownames(mat)

  if (!setequal(sample_ids, meta$sample_id)) {
    missing_in_meta <- setdiff(sample_ids, meta$sample_id)
    missing_in_mat <- setdiff(meta$sample_id, sample_ids)
    stop(
      "Sample mismatch in ", dataset_name,
      "\nMissing in metadata: ", paste(missing_in_meta, collapse = ", "),
      "\nMissing in matrix: ", paste(missing_in_mat, collapse = ", ")
    )
  }

  meta_sub <- meta[match(sample_ids, meta$sample_id), ]

  if (!identical(meta_sub$sample_id, sample_ids)) {
    stop("Metadata ordering failed in ", dataset_name)
  }

  votu_ids <- colnames(mat)

  dataset_results <- vector("list", length(votu_ids) * 3)
  idx <- 1

  for (votu in votu_ids) {
    x <- mat[, votu]

    r1 <- binary_fisher_one_votu(
      x = x,
      group = meta_sub$salt,
      group_a = "HS",
      group_b = "LS",
      comparison_name = "salt_HS_vs_LS"
    )
    r1$votu_id <- votu
    r1$dataset <- dataset_name

    r2 <- binary_fisher_one_votu(
      x = x,
      group = meta_sub$bp,
      group_a = "HT",
      group_b = "NOR",
      comparison_name = "bp_HT_vs_NOR"
    )
    r2$votu_id <- votu
    r2$dataset <- dataset_name

    r3 <- four_group_fisher_one_votu(
      x = x,
      group = meta_sub$four_group,
      comparison_name = "four_group"
    )
    r3$votu_id <- votu
    r3$dataset <- dataset_name

    dataset_results[[idx]] <- r1; idx <- idx + 1
    dataset_results[[idx]] <- r2; idx <- idx + 1
    dataset_results[[idx]] <- r3; idx <- idx + 1
  }

  dataset_df <- do.call(rbind, dataset_results)

  all_results[[dataset_name]] <- dataset_df
}

res <- do.call(rbind, all_results)

# FDR within dataset x comparison
res$FDR <- NA_real_

for (ds in unique(res$dataset)) {
  for (cmp in unique(res$comparison)) {
    ii <- which(res$dataset == ds & res$comparison == cmp)
    res$FDR[ii] <- p.adjust(res$p_value[ii], method = "BH")
  }
}

# reorder columns
res <- res[, c(
  "dataset", "comparison", "votu_id",
  "group_a", "group_b",
  "n_a", "n_b",
  "present_a", "present_b",
  "prevalence_a", "prevalence_b",
  "prevalence_diff", "abs_prevalence_diff",
  "odds_ratio", "p_value", "FDR"
)]

out_all <- file.path(out_dir, "full60_votu_presence_screening_all.tsv")
write.table(res, out_all, sep = "\t", quote = FALSE, row.names = FALSE)

top_nominal <- subset(res, p_value < 0.05 & abs_prevalence_diff >= 0.20)
top_nominal <- top_nominal[order(top_nominal$p_value, -top_nominal$abs_prevalence_diff), ]

out_top <- file.path(out_dir, "full60_votu_presence_screening_top_nominal_p005_prevdiff20.tsv")
write.table(top_nominal, out_top, sep = "\t", quote = FALSE, row.names = FALSE)

summary_rows <- do.call(rbind, lapply(split(res, paste(res$dataset, res$comparison, sep = "||")), function(df) {
  data.frame(
    dataset = unique(df$dataset),
    comparison = unique(df$comparison),
    n_votus = nrow(df),
    n_nominal_p005 = sum(df$p_value < 0.05, na.rm = TRUE),
    n_nominal_p005_prevdiff20 = sum(df$p_value < 0.05 & df$abs_prevalence_diff >= 0.20, na.rm = TRUE),
    n_FDR_010 = sum(df$FDR < 0.10, na.rm = TRUE),
    n_FDR_005 = sum(df$FDR < 0.05, na.rm = TRUE),
    min_p = min(df$p_value, na.rm = TRUE),
    min_FDR = min(df$FDR, na.rm = TRUE),
    max_abs_prevalence_diff = max(df$abs_prevalence_diff, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))

summary_rows <- summary_rows[order(summary_rows$dataset, summary_rows$comparison), ]

out_summary <- file.path(out_dir, "full60_votu_presence_screening_summary.tsv")
write.table(summary_rows, out_summary, sep = "\t", quote = FALSE, row.names = FALSE)

cat("Finished\n")
cat("All results:", out_all, "\n")
cat("Top nominal:", out_top, "\n")
cat("Summary:", out_summary, "\n")
cat("Rows all:", nrow(res), "\n")
cat("Rows top nominal:", nrow(top_nominal), "\n")
