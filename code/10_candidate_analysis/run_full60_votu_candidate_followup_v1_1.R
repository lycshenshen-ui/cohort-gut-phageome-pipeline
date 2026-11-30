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

presence_screening_path <- file.path(
  project,
  "reports",
  "votu_presence_screening",
  "full60_votu_presence_screening_all.tsv"
)

out_dir <- file.path(project, "reports", "votu_candidate_followup")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# ⚠️ 跑之前先确认这两个 numreads 文件名对不对！
#    先在命令行跑： ls <matrix_dir>
#    确认里面 numreads 矩阵是不是就叫 id90_numreads_matrix.tsv / id95_numreads_matrix.tsv
#    如果不是（比如叫 id90_numreads_breadth75_matrix.tsv 之类），改下面两行的文件名。
# ============================================================
datasets <- list(
  id90_full2143 = list(
    presence = file.path(matrix_dir, "id90_presence_breadth75_matrix.tsv"),
    numreads = file.path(matrix_dir, "id90_numreads_matrix.tsv")   # ← 确认文件名
  ),
  id95_full2143 = list(
    presence = file.path(matrix_dir, "id95_presence_breadth75_matrix.tsv"),
    numreads = file.path(matrix_dir, "id95_numreads_matrix.tsv")   # ← 确认文件名
  )
)

# === 保险1：跑之前自动检查所有输入矩阵是否存在（文件名不对会在最前面清晰报错，而非跑到中途才崩）===
for (dataset_name in names(datasets)) {
  if (!file.exists(datasets[[dataset_name]]$presence)) {
    stop("Presence matrix not found: ", datasets[[dataset_name]]$presence)
  }
  if (!file.exists(datasets[[dataset_name]]$numreads)) {
    stop("Numreads matrix not found: ", datasets[[dataset_name]]$numreads,
         "\n（先跑 ls <matrix_dir> 确认 numreads 矩阵的真实文件名，改上面的 datasets 定义）")
  }
}

continuous_vars <- c(
  "mBP",
  "SBP",
  "DBP",
  "salt_intake",
  "renin",
  "aldosterone",
  "age",
  "BMI",
  "eGFR"
)

read_feature_matrix_as_samples <- function(path, force_binary = FALSE) {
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

  feature_ids <- tab[[1]]
  mat <- as.matrix(tab[, -1, drop = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- feature_ids

  sample_mat <- t(mat)

  if (force_binary) {
    sample_mat[sample_mat > 0] <- 1
    sample_mat[sample_mat <= 0] <- 0
  }

  return(sample_mat)
}

align_meta <- function(mat, meta) {
  sample_ids <- rownames(mat)

  if (!setequal(sample_ids, meta$sample_id)) {
    missing_in_meta <- setdiff(sample_ids, meta$sample_id)
    missing_in_mat <- setdiff(meta$sample_id, sample_ids)
    stop(
      "Sample mismatch",
      "\nMissing in metadata: ", paste(missing_in_meta, collapse = ", "),
      "\nMissing in matrix: ", paste(missing_in_mat, collapse = ", ")
    )
  }

  meta_sub <- meta[match(sample_ids, meta$sample_id), ]

  if (!identical(meta_sub$sample_id, sample_ids)) {
    stop("Metadata ordering failed")
  }

  return(meta_sub)
}

fisher_binary_comparison <- function(x, group, group_a, group_b, comparison_name) {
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
    prevalence_diff = prev_a - prev_b,
    abs_prevalence_diff = abs(prev_a - prev_b),
    odds_ratio = odds_ratio,
    p_value = p_value,
    stringsAsFactors = FALSE
  )
}

wilcox_abundance_comparison <- function(x, group, group_a, group_b, comparison_name) {
  keep <- group %in% c(group_a, group_b)
  x2 <- x[keep]
  g2 <- droplevels(factor(group[keep], levels = c(group_a, group_b)))

  xa <- x2[g2 == group_a]
  xb <- x2[g2 == group_b]

  mean_a <- mean(xa, na.rm = TRUE)
  mean_b <- mean(xb, na.rm = TRUE)
  median_a <- median(xa, na.rm = TRUE)
  median_b <- median(xb, na.rm = TRUE)

  if (length(unique(x2)) <= 1) {
    p_value <- 1
  } else {
    wt <- suppressWarnings(wilcox.test(xa, xb, exact = FALSE))
    p_value <- wt$p.value
  }

  data.frame(
    comparison = comparison_name,
    group_a = group_a,
    group_b = group_b,
    n_a = length(xa),
    n_b = length(xb),
    mean_a = mean_a,
    mean_b = mean_b,
    median_a = median_a,
    median_b = median_b,
    mean_diff = mean_a - mean_b,
    median_diff = median_a - median_b,
    p_value = p_value,
    stringsAsFactors = FALSE
  )
}

kruskal_four_group_abundance <- function(x, group, comparison_name = "four_group") {
  g <- factor(group)

  if (length(unique(x)) <= 1) {
    p_value <- 1
  } else {
    kt <- suppressWarnings(kruskal.test(x ~ g))
    p_value <- kt$p.value
  }

  means <- tapply(x, g, mean, na.rm = TRUE)
  medians <- tapply(x, g, median, na.rm = TRUE)

  max_group <- names(means)[which.max(means)]
  min_group <- names(means)[which.min(means)]

  data.frame(
    comparison = comparison_name,
    group_a = max_group,
    group_b = min_group,
    n_a = sum(g == max_group),
    n_b = sum(g == min_group),
    mean_a = max(means, na.rm = TRUE),
    mean_b = min(means, na.rm = TRUE),
    median_a = medians[max_group],
    median_b = medians[min_group],
    mean_diff = max(means, na.rm = TRUE) - min(means, na.rm = TRUE),
    median_diff = medians[max_group] - medians[min_group],
    p_value = p_value,
    stringsAsFactors = FALSE
  )
}

spearman_one_votu <- function(x, y, phenotype_name) {
  keep <- is.finite(x) & is.finite(y)

  if (sum(keep) < 10 || length(unique(x[keep])) <= 1 || length(unique(y[keep])) <= 1) {
    rho <- NA_real_
    p_value <- 1
    n <- sum(keep)
  } else {
    ct <- suppressWarnings(cor.test(x[keep], y[keep], method = "spearman", exact = FALSE))
    rho <- unname(ct$estimate)
    p_value <- ct$p.value
    n <- sum(keep)
  }

  data.frame(
    phenotype = phenotype_name,
    n = n,
    spearman_rho = rho,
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

for (v in continuous_vars) {
  if (v %in% colnames(meta)) {
    meta[[v]] <- suppressWarnings(as.numeric(meta[[v]]))
  }
}

available_continuous_vars <- continuous_vars[continuous_vars %in% colnames(meta)]
cat("Available continuous variables:", paste(available_continuous_vars, collapse = ", "), "\n")

# --------------------------
# 7. HSHT vs others: presence
# --------------------------

hsht_presence_results <- list()
abundance_results <- list()
continuous_results <- list()

for (dataset_name in names(datasets)) {
  cat("Processing dataset:", dataset_name, "\n")

  presence_mat <- read_feature_matrix_as_samples(datasets[[dataset_name]]$presence, force_binary = TRUE)
  numreads_mat <- read_feature_matrix_as_samples(datasets[[dataset_name]]$numreads, force_binary = FALSE)

  meta_sub <- align_meta(presence_mat, meta)

  if (!identical(rownames(presence_mat), rownames(numreads_mat))) {
    stop("Presence and numreads rownames not identical in ", dataset_name)
  }

  # === 保险2：检查 presence 与 numreads 的 vOTU 列是否一致，并强制按 presence 顺序对齐 ===
  # 后面用 numreads_rel[, votu]（按 presence 的 vOTU 名取列），若两矩阵 vOTU 不一致会取错/报错
  if (!setequal(colnames(presence_mat), colnames(numreads_mat))) {
    stop("Presence and numreads vOTU IDs do not match in ", dataset_name)
  }
  numreads_mat <- numreads_mat[, colnames(presence_mat), drop = FALSE]

  # Relative abundance for abundance screening
  row_totals <- rowSums(numreads_mat, na.rm = TRUE)
  numreads_rel <- numreads_mat
  numreads_rel[row_totals > 0, ] <- sweep(numreads_mat[row_totals > 0, , drop = FALSE], 1, row_totals[row_totals > 0], "/")
  numreads_rel[row_totals == 0, ] <- 0

  votu_ids <- colnames(presence_mat)

  # 7. HSHT vs others presence
  hsht_group <- ifelse(meta_sub$four_group == "HSHT", "HSHT", "Others")
  hsht_group <- factor(hsht_group, levels = c("HSHT", "Others"))

  hsht_list <- vector("list", length(votu_ids))

  for (i in seq_along(votu_ids)) {
    votu <- votu_ids[i]
    r <- fisher_binary_comparison(
      x = presence_mat[, votu],
      group = hsht_group,
      group_a = "HSHT",
      group_b = "Others",
      comparison_name = "HSHT_vs_others"
    )
    r$dataset <- dataset_name
    r$votu_id <- votu
    hsht_list[[i]] <- r
  }

  hsht_df <- do.call(rbind, hsht_list)
  hsht_df$FDR <- p.adjust(hsht_df$p_value, method = "BH")
  hsht_presence_results[[dataset_name]] <- hsht_df

  # --------------------------
  # 8. abundance-level screening
  # --------------------------

  # === 修改点1：abundance_list 预分配（原为 list()，2143×4 次追加会慢）===
  abundance_list <- vector("list", length(votu_ids) * 4)
  idx <- 1

  for (votu in votu_ids) {
    x <- numreads_rel[, votu]

    r1 <- wilcox_abundance_comparison(
      x = x,
      group = meta_sub$salt,
      group_a = "HS",
      group_b = "LS",
      comparison_name = "salt_HS_vs_LS"
    )
    r1$dataset <- dataset_name
    r1$votu_id <- votu

    r2 <- wilcox_abundance_comparison(
      x = x,
      group = meta_sub$bp,
      group_a = "HT",
      group_b = "NOR",
      comparison_name = "bp_HT_vs_NOR"
    )
    r2$dataset <- dataset_name
    r2$votu_id <- votu

    r3 <- kruskal_four_group_abundance(
      x = x,
      group = meta_sub$four_group,
      comparison_name = "four_group"
    )
    r3$dataset <- dataset_name
    r3$votu_id <- votu

    r4 <- wilcox_abundance_comparison(
      x = x,
      group = hsht_group,
      group_a = "HSHT",
      group_b = "Others",
      comparison_name = "HSHT_vs_others"
    )
    r4$dataset <- dataset_name
    r4$votu_id <- votu

    abundance_list[[idx]] <- r1; idx <- idx + 1
    abundance_list[[idx]] <- r2; idx <- idx + 1
    abundance_list[[idx]] <- r3; idx <- idx + 1
    abundance_list[[idx]] <- r4; idx <- idx + 1
  }

  abundance_df <- do.call(rbind, abundance_list)

  abundance_df$FDR <- NA_real_
  for (cmp in unique(abundance_df$comparison)) {
    ii <- which(abundance_df$comparison == cmp)
    abundance_df$FDR[ii] <- p.adjust(abundance_df$p_value[ii], method = "BH")
  }

  abundance_results[[dataset_name]] <- abundance_df

  # --------------------------
  # 9. continuous phenotype association
  # --------------------------

  # Use relative abundance for continuous association
  # Also log transform to reduce extreme dominance
  # log_rel = log10(relative abundance + small pseudo-count)
  pseudo <- 1e-8
  log_rel <- log10(numreads_rel + pseudo)

  # === 修改点2：continuous_list 预分配（原为 list()，2143×9 次追加=性能灾难，必修）===
  continuous_list <- vector("list", length(votu_ids) * length(available_continuous_vars))
  idx <- 1

  for (votu in votu_ids) {
    x <- log_rel[, votu]

    for (phen in available_continuous_vars) {
      y <- meta_sub[[phen]]

      r <- spearman_one_votu(
        x = x,
        y = y,
        phenotype_name = phen
      )

      r$dataset <- dataset_name
      r$votu_id <- votu
      continuous_list[[idx]] <- r
      idx <- idx + 1
    }
  }

  continuous_df <- do.call(rbind, continuous_list)

  continuous_df$FDR <- NA_real_
  for (phen in unique(continuous_df$phenotype)) {
    ii <- which(continuous_df$phenotype == phen)
    continuous_df$FDR[ii] <- p.adjust(continuous_df$p_value[ii], method = "BH")
  }

  continuous_results[[dataset_name]] <- continuous_df
}

hsht_presence_all <- do.call(rbind, hsht_presence_results)
abundance_all <- do.call(rbind, abundance_results)
continuous_all <- do.call(rbind, continuous_results)

# reorder columns
hsht_presence_all <- hsht_presence_all[, c(
  "dataset", "comparison", "votu_id",
  "group_a", "group_b", "n_a", "n_b",
  "present_a", "present_b",
  "prevalence_a", "prevalence_b",
  "prevalence_diff", "abs_prevalence_diff",
  "odds_ratio", "p_value", "FDR"
)]

abundance_all <- abundance_all[, c(
  "dataset", "comparison", "votu_id",
  "group_a", "group_b", "n_a", "n_b",
  "mean_a", "mean_b", "median_a", "median_b",
  "mean_diff", "median_diff",
  "p_value", "FDR"
)]

continuous_all <- continuous_all[, c(
  "dataset", "phenotype", "votu_id",
  "n", "spearman_rho", "p_value", "FDR"
)]

write.table(
  hsht_presence_all,
  file.path(out_dir, "full60_HSHT_vs_others_presence.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  abundance_all,
  file.path(out_dir, "full60_votu_abundance_screening.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  continuous_all,
  file.path(out_dir, "full60_votu_continuous_phenotype_spearman.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Summary tables
summary_hsht <- do.call(rbind, lapply(split(hsht_presence_all, hsht_presence_all$dataset), function(df) {
  data.frame(
    dataset = unique(df$dataset),
    comparison = "HSHT_vs_others",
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

summary_abundance <- do.call(rbind, lapply(split(abundance_all, paste(abundance_all$dataset, abundance_all$comparison, sep = "||")), function(df) {
  data.frame(
    dataset = unique(df$dataset),
    comparison = unique(df$comparison),
    n_votus = nrow(df),
    n_nominal_p005 = sum(df$p_value < 0.05, na.rm = TRUE),
    n_FDR_010 = sum(df$FDR < 0.10, na.rm = TRUE),
    n_FDR_005 = sum(df$FDR < 0.05, na.rm = TRUE),
    min_p = min(df$p_value, na.rm = TRUE),
    min_FDR = min(df$FDR, na.rm = TRUE),
    max_abs_mean_diff = max(abs(df$mean_diff), na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))

summary_continuous <- do.call(rbind, lapply(split(continuous_all, paste(continuous_all$dataset, continuous_all$phenotype, sep = "||")), function(df) {
  data.frame(
    dataset = unique(df$dataset),
    phenotype = unique(df$phenotype),
    n_votus = nrow(df),
    n_nominal_p005 = sum(df$p_value < 0.05, na.rm = TRUE),
    n_abs_rho_ge_030_p005 = sum(abs(df$spearman_rho) >= 0.30 & df$p_value < 0.05, na.rm = TRUE),
    n_FDR_010 = sum(df$FDR < 0.10, na.rm = TRUE),
    n_FDR_005 = sum(df$FDR < 0.05, na.rm = TRUE),
    min_p = min(df$p_value, na.rm = TRUE),
    min_FDR = min(df$FDR, na.rm = TRUE),
    max_abs_rho = max(abs(df$spearman_rho), na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))

write.table(summary_hsht, file.path(out_dir, "summary_HSHT_vs_others_presence.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(summary_abundance, file.path(out_dir, "summary_abundance_screening.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(summary_continuous, file.path(out_dir, "summary_continuous_phenotype.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# --------------------------
# 10. candidate ranking
# --------------------------

# Build candidate universe from:
# 1. previous presence nominal candidates
# 2. HSHT presence candidates
# 3. abundance nominal candidates
# 4. continuous nominal candidates with abs rho >= 0.30

candidate_ids <- character()

if (file.exists(presence_screening_path)) {
  old_presence <- read.table(
    presence_screening_path,
    header = TRUE,
    sep = "\t",
    quote = "",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  candidate_ids <- c(
    candidate_ids,
    old_presence$votu_id[
      old_presence$p_value < 0.05 &
      old_presence$abs_prevalence_diff >= 0.20
    ]
  )
}

candidate_ids <- c(
  candidate_ids,
  hsht_presence_all$votu_id[
    hsht_presence_all$p_value < 0.05 &
    hsht_presence_all$abs_prevalence_diff >= 0.20
  ],
  abundance_all$votu_id[
    abundance_all$p_value < 0.05
  ],
  continuous_all$votu_id[
    continuous_all$p_value < 0.05 &
    abs(continuous_all$spearman_rho) >= 0.30
  ]
)

candidate_ids <- sort(unique(candidate_ids))

score_rows <- lapply(candidate_ids, function(votu) {
  old_presence_support <- 0
  old_presence_best_p <- NA_real_
  old_presence_best_diff <- NA_real_

  if (exists("old_presence")) {
    op <- old_presence[old_presence$votu_id == votu, , drop = FALSE]
    old_presence_support <- sum(op$p_value < 0.05 & op$abs_prevalence_diff >= 0.20, na.rm = TRUE)
    old_presence_best_p <- ifelse(nrow(op) > 0, min(op$p_value, na.rm = TRUE), NA_real_)
    old_presence_best_diff <- ifelse(nrow(op) > 0, max(op$abs_prevalence_diff, na.rm = TRUE), NA_real_)
  }

  hp <- hsht_presence_all[hsht_presence_all$votu_id == votu, , drop = FALSE]
  hsht_support <- sum(hp$p_value < 0.05 & hp$abs_prevalence_diff >= 0.20, na.rm = TRUE)
  hsht_best_p <- ifelse(nrow(hp) > 0, min(hp$p_value, na.rm = TRUE), NA_real_)
  hsht_best_diff <- ifelse(nrow(hp) > 0, max(hp$abs_prevalence_diff, na.rm = TRUE), NA_real_)

  ab <- abundance_all[abundance_all$votu_id == votu, , drop = FALSE]
  abundance_support <- sum(ab$p_value < 0.05, na.rm = TRUE)
  abundance_best_p <- ifelse(nrow(ab) > 0, min(ab$p_value, na.rm = TRUE), NA_real_)

  co <- continuous_all[continuous_all$votu_id == votu, , drop = FALSE]
  continuous_support <- sum(co$p_value < 0.05 & abs(co$spearman_rho) >= 0.30, na.rm = TRUE)
  continuous_best_p <- ifelse(nrow(co) > 0, min(co$p_value, na.rm = TRUE), NA_real_)
  continuous_max_abs_rho <- ifelse(nrow(co) > 0, max(abs(co$spearman_rho), na.rm = TRUE), NA_real_)

  # id90/id95 support: candidate appears in both datasets in old presence/HSHT/abundance/continuous
  support_datasets <- unique(c(
    if (exists("old_presence")) old_presence$dataset[
      old_presence$votu_id == votu &
      old_presence$p_value < 0.05
    ] else character(),
    hp$dataset[hp$p_value < 0.05],
    ab$dataset[ab$p_value < 0.05],
    co$dataset[co$p_value < 0.05 & abs(co$spearman_rho) >= 0.30]
  ))

  id90_id95_both <- all(c("id90_full2143", "id95_full2143") %in% support_datasets)

  # simple score
  score <- 0
  score <- score + old_presence_support
  score <- score + hsht_support
  score <- score + abundance_support
  score <- score + continuous_support
  score <- score + ifelse(id90_id95_both, 2, 0)

  data.frame(
    votu_id = votu,
    score = score,
    id90_id95_both = id90_id95_both,
    old_presence_support = old_presence_support,
    old_presence_best_p = old_presence_best_p,
    old_presence_best_abs_prevalence_diff = old_presence_best_diff,
    hsht_presence_support = hsht_support,
    hsht_best_p = hsht_best_p,
    hsht_best_abs_prevalence_diff = hsht_best_diff,
    abundance_support = abundance_support,
    abundance_best_p = abundance_best_p,
    continuous_support = continuous_support,
    continuous_best_p = continuous_best_p,
    continuous_max_abs_rho = continuous_max_abs_rho,
    stringsAsFactors = FALSE
  )
})

candidate_ranking <- do.call(rbind, score_rows)
candidate_ranking <- candidate_ranking[order(-candidate_ranking$score, candidate_ranking$old_presence_best_p, candidate_ranking$abundance_best_p), ]

write.table(
  candidate_ranking,
  file.path(out_dir, "full60_candidate_ranking_v1.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

top_ranking <- head(candidate_ranking, 50)

write.table(
  top_ranking,
  file.path(out_dir, "full60_candidate_ranking_top50_v1.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("Finished\n")
cat("HSHT presence rows:", nrow(hsht_presence_all), "\n")
cat("Abundance rows:", nrow(abundance_all), "\n")
cat("Continuous rows:", nrow(continuous_all), "\n")
cat("Candidate ranking rows:", nrow(candidate_ranking), "\n")
cat("Output dir:", out_dir, "\n")
