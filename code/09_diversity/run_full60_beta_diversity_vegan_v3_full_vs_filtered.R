#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(vegan)
})

project <- Sys.getenv("PHAGEOME_PROJECT")
if (!nzchar(project)) stop("Set PHAGEOME_PROJECT (see config/config.example.sh)")

matrix_dir <- file.path(
  project,
  "08_abundance_metaspades",
  "full60_conservative",
  "matrices_identity"
)

filtered_dir <- file.path(
  matrix_dir,
  "filtered_prevalence20"
)

metadata_file <- file.path(
  project,
  "00_metadata",
  "full60_analysis_metadata_with_factors.tsv"
)

out_dir <- file.path(project, "reports", "beta_diversity_v3_full_vs_filtered")
plot_dir <- file.path(out_dir, "plots")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(20260629)

datasets <- list(
  id90_full2143 = list(
    identity = "id90",
    feature_set = "full2143",
    presence = file.path(matrix_dir, "id90_presence_breadth75_matrix.tsv"),
    numreads = file.path(matrix_dir, "id90_numreads_matrix.tsv"),
    expected_votus = 2143
  ),
  id90_prev20 = list(
    identity = "id90",
    feature_set = "prevalence20",
    presence = file.path(filtered_dir, "id90_prevalence20_presence_matrix.tsv"),
    numreads = file.path(filtered_dir, "id90_prevalence20_numreads_matrix.tsv"),
    expected_votus = 88
  ),
  id95_full2143 = list(
    identity = "id95",
    feature_set = "full2143",
    presence = file.path(matrix_dir, "id95_presence_breadth75_matrix.tsv"),
    numreads = file.path(matrix_dir, "id95_numreads_matrix.tsv"),
    expected_votus = 2143
  ),
  id95_prev20 = list(
    identity = "id95",
    feature_set = "prevalence20",
    presence = file.path(filtered_dir, "id95_prevalence20_presence_matrix.tsv"),
    numreads = file.path(filtered_dir, "id95_prevalence20_numreads_matrix.tsv"),
    expected_votus = 71
  )
)

metadata <- read.table(
  metadata_file,
  header = TRUE,
  sep = "\t",
  quote = "",
  comment.char = "",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_meta_cols <- c("sample_id", "four_group", "salt", "bp")
missing_meta_cols <- setdiff(required_meta_cols, colnames(metadata))

if (length(missing_meta_cols) > 0) {
  stop("Missing metadata columns: ", paste(missing_meta_cols, collapse = ", "))
}

metadata$four_group <- factor(metadata$four_group, levels = c("HSHT", "HSNOR", "LSHT", "LSNOR"))
metadata$salt <- factor(metadata$salt, levels = c("HS", "LS"))
metadata$bp <- factor(metadata$bp, levels = c("HT", "NOR"))

if (nrow(metadata) != 60) {
  stop("Expected 60 metadata rows, got ", nrow(metadata))
}

if (any(duplicated(metadata$sample_id))) {
  stop("Duplicated sample_id in metadata")
}

read_votu_matrix_as_samples <- function(path, expected_votus) {
  if (!file.exists(path)) {
    stop("Missing input matrix: ", path)
  }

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
    stop("First column must be votu_id in ", path)
  }

  if (nrow(tab) != expected_votus) {
    stop(
      "Unexpected vOTU count in ", path,
      ": expected ", expected_votus,
      ", got ", nrow(tab)
    )
  }

  votu_ids <- tab[[1]]
  mat <- as.matrix(tab[, -1, drop = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- votu_ids

  sample_mat <- t(mat)

  if (any(is.na(sample_mat))) {
    stop("NA found in ", path)
  }

  if (any(sample_mat < 0)) {
    stop("Negative value found in ", path)
  }

  return(sample_mat)
}

make_pcoa <- function(dist_obj) {
  p <- cmdscale(dist_obj, eig = TRUE, k = 2)

  coords <- as.data.frame(p$points)
  colnames(coords) <- c("PCoA1", "PCoA2")
  coords$sample_id <- rownames(coords)

  eig <- p$eig
  positive_eig <- eig[eig > 0]
  explained <- positive_eig / sum(positive_eig)

  coords$PCoA1_percent <- explained[1] * 100
  coords$PCoA2_percent <- explained[2] * 100

  return(coords)
}

extract_adonis2 <- function(fit, dataset_name, identity, feature_set, distance_name, model_name) {
  fit_df <- as.data.frame(fit)
  fit_df$term <- rownames(fit_df)

  out <- data.frame(
    dataset = dataset_name,
    identity = identity,
    feature_set = feature_set,
    distance = distance_name,
    model = model_name,
    term = fit_df$term,
    Df = fit_df$Df,
    SumOfSqs = fit_df$SumOfSqs,
    R2 = fit_df$R2,
    F = fit_df$F,
    p_value = fit_df$`Pr(>F)`,
    permutations = 999,
    stringsAsFactors = FALSE
  )

  rownames(out) <- NULL
  return(out)
}

run_permanova_terms <- function(dist_obj, meta, dataset_name, identity, feature_set, distance_name) {
  fit <- adonis2(
    dist_obj ~ salt * bp,
    data = meta,
    permutations = 999,
    by = "terms"
  )

  extract_adonis2(
    fit = fit,
    dataset_name = dataset_name,
    identity = identity,
    feature_set = feature_set,
    distance_name = distance_name,
    model_name = "salt_star_bp_by_terms"
  )
}

run_order_check <- function(dist_obj, meta, dataset_name, identity, feature_set, distance_name) {
  fit_salt_first <- adonis2(
    dist_obj ~ salt + bp + salt:bp,
    data = meta,
    permutations = 999,
    by = "terms"
  )

  fit_bp_first <- adonis2(
    dist_obj ~ bp + salt + salt:bp,
    data = meta,
    permutations = 999,
    by = "terms"
  )

  out1 <- extract_adonis2(
    fit = fit_salt_first,
    dataset_name = dataset_name,
    identity = identity,
    feature_set = feature_set,
    distance_name = distance_name,
    model_name = "salt_first"
  )

  out2 <- extract_adonis2(
    fit = fit_bp_first,
    dataset_name = dataset_name,
    identity = identity,
    feature_set = feature_set,
    distance_name = distance_name,
    model_name = "bp_first"
  )

  rbind(out1, out2)
}

run_permdisp_one <- function(dist_obj, group, dataset_name, identity, feature_set, distance_name, factor_name) {
  bd <- betadisper(dist_obj, group)
  pt <- permutest(bd, permutations = 999)

  tab <- as.data.frame(pt$tab)

  out <- data.frame(
    dataset = dataset_name,
    identity = identity,
    feature_set = feature_set,
    distance = distance_name,
    factor = factor_name,
    Df_groups = tab["Groups", "Df"],
    Df_residuals = tab["Residuals", "Df"],
    SumOfSqs_groups = tab["Groups", "Sum Sq"],
    SumOfSqs_residuals = tab["Residuals", "Sum Sq"],
    MeanSq_groups = tab["Groups", "Mean Sq"],
    MeanSq_residuals = tab["Residuals", "Mean Sq"],
    F = tab["Groups", "F"],
    p_value = tab["Groups", "Pr(>F)"],
    permutations = 999,
    stringsAsFactors = FALSE
  )

  rownames(out) <- NULL
  return(out)
}

plot_pcoa <- function(pcoa, meta, dataset_name, distance_name, color_factor) {
  plot_data <- merge(
    pcoa,
    meta[, c("sample_id", "four_group", "salt", "bp")],
    by = "sample_id",
    all.x = TRUE,
    sort = FALSE
  )

  pc1 <- unique(plot_data$PCoA1_percent)[1]
  pc2 <- unique(plot_data$PCoA2_percent)[1]

  groups <- as.factor(plot_data[[color_factor]])
  group_levels <- levels(groups)
  cols <- seq_along(group_levels)
  point_cols <- cols[as.integer(groups)]

  pdf_file <- file.path(
    plot_dir,
    paste0("PCoA_", dataset_name, "_", distance_name, "_by_", color_factor, ".pdf")
  )

  png_file <- file.path(
    plot_dir,
    paste0("PCoA_", dataset_name, "_", distance_name, "_by_", color_factor, ".png")
  )

  pdf(pdf_file, width = 6, height = 5)
  plot(
    plot_data$PCoA1,
    plot_data$PCoA2,
    col = point_cols,
    pch = 19,
    xlab = sprintf("PCoA1 (%.2f%%)", pc1),
    ylab = sprintf("PCoA2 (%.2f%%)", pc2),
    main = paste(dataset_name, distance_name, "by", color_factor)
  )
  legend("topright", legend = group_levels, col = cols, pch = 19, bty = "n")
  dev.off()

  png(png_file, width = 1800, height = 1500, res = 300)
  plot(
    plot_data$PCoA1,
    plot_data$PCoA2,
    col = point_cols,
    pch = 19,
    xlab = sprintf("PCoA1 (%.2f%%)", pc1),
    ylab = sprintf("PCoA2 (%.2f%%)", pc2),
    main = paste(dataset_name, distance_name, "by", color_factor)
  )
  legend("topright", legend = group_levels, col = cols, pch = 19, bty = "n")
  dev.off()
}

all_pcoa <- list()
all_permanova_terms <- list()
all_permanova_order <- list()
all_permdisp <- list()
all_distance_summary <- list()
all_matrix_qc <- list()

for (dataset_name in names(datasets)) {
  message("Processing ", dataset_name)

  dataset <- datasets[[dataset_name]]

  presence_mat <- read_votu_matrix_as_samples(
    dataset$presence,
    dataset$expected_votus
  )

  numreads_mat <- read_votu_matrix_as_samples(
    dataset$numreads,
    dataset$expected_votus
  )

  if (!identical(rownames(presence_mat), rownames(numreads_mat))) {
    stop("Sample order differs between presence and numreads for ", dataset_name)
  }

  sample_ids <- rownames(presence_mat)

  if (!setequal(sample_ids, metadata$sample_id)) {
    stop("Sample mismatch between matrices and metadata for ", dataset_name)
  }

  meta_sub <- metadata[match(sample_ids, metadata$sample_id), ]

  if (!identical(meta_sub$sample_id, sample_ids)) {
    stop("Metadata ordering failed for ", dataset_name)
  }

  if (any(rowSums(presence_mat) <= 0)) {
    stop("Zero-richness sample found in presence matrix for ", dataset_name)
  }

  if (any(rowSums(numreads_mat) <= 0)) {
    stop("Zero-total sample found in numreads matrix for ", dataset_name)
  }

  numreads_rel <- decostand(numreads_mat, method = "total", MARGIN = 1)

  rel_row_sums <- rowSums(numreads_rel)

  if (max(abs(rel_row_sums - 1)) > 1e-8) {
    stop("Relative abundance row sums are not 1 for ", dataset_name)
  }

  all_matrix_qc[[dataset_name]] <- data.frame(
    dataset = dataset_name,
    identity = dataset$identity,
    feature_set = dataset$feature_set,
    expected_votus = dataset$expected_votus,
    n_samples = nrow(presence_mat),
    n_votus_presence = ncol(presence_mat),
    n_votus_numreads = ncol(numreads_mat),
    min_presence_richness = min(rowSums(presence_mat)),
    median_presence_richness = median(rowSums(presence_mat)),
    max_presence_richness = max(rowSums(presence_mat)),
    min_numreads_total = min(rowSums(numreads_mat)),
    median_numreads_total = median(rowSums(numreads_mat)),
    max_numreads_total = max(rowSums(numreads_mat)),
    min_rel_total = min(rel_row_sums),
    max_rel_total = max(rel_row_sums),
    stringsAsFactors = FALSE
  )

  distances <- list(
    Jaccard = vegdist(presence_mat, method = "jaccard", binary = TRUE),
    BrayCurtis = vegdist(numreads_rel, method = "bray")
  )

  for (distance_name in names(distances)) {
    message("  Distance: ", distance_name)

    dist_obj <- distances[[distance_name]]

    pcoa <- make_pcoa(dist_obj)
    pcoa$dataset <- dataset_name
    pcoa$identity <- dataset$identity
    pcoa$feature_set <- dataset$feature_set
    pcoa$distance <- distance_name

    pcoa <- merge(
      pcoa,
      meta_sub[, c("sample_id", "four_group", "salt", "bp")],
      by = "sample_id",
      all.x = TRUE,
      sort = FALSE
    )

    all_pcoa[[paste(dataset_name, distance_name, sep = "_")]] <- pcoa

    permanova_terms <- run_permanova_terms(
      dist_obj = dist_obj,
      meta = meta_sub,
      dataset_name = dataset_name,
      identity = dataset$identity,
      feature_set = dataset$feature_set,
      distance_name = distance_name
    )

    all_permanova_terms[[paste(dataset_name, distance_name, sep = "_")]] <- permanova_terms

    order_check <- run_order_check(
      dist_obj = dist_obj,
      meta = meta_sub,
      dataset_name = dataset_name,
      identity = dataset$identity,
      feature_set = dataset$feature_set,
      distance_name = distance_name
    )

    all_permanova_order[[paste(dataset_name, distance_name, sep = "_")]] <- order_check

    permdisp <- rbind(
      run_permdisp_one(dist_obj, meta_sub$salt, dataset_name, dataset$identity, dataset$feature_set, distance_name, "salt"),
      run_permdisp_one(dist_obj, meta_sub$bp, dataset_name, dataset$identity, dataset$feature_set, distance_name, "bp"),
      run_permdisp_one(dist_obj, meta_sub$four_group, dataset_name, dataset$identity, dataset$feature_set, distance_name, "four_group")
    )

    all_permdisp[[paste(dataset_name, distance_name, sep = "_")]] <- permdisp

    d_values <- as.vector(dist_obj)

    all_distance_summary[[paste(dataset_name, distance_name, sep = "_")]] <- data.frame(
      dataset = dataset_name,
      identity = dataset$identity,
      feature_set = dataset$feature_set,
      distance = distance_name,
      n_samples = length(sample_ids),
      n_votus = dataset$expected_votus,
      min_distance = min(d_values),
      median_distance = median(d_values),
      mean_distance = mean(d_values),
      max_distance = max(d_values),
      stringsAsFactors = FALSE
    )

    # plot_pcoa(pcoa, meta_sub, dataset_name, distance_name, "four_group")
    # plot_pcoa(pcoa, meta_sub, dataset_name, distance_name, "salt")
    # plot_pcoa(pcoa, meta_sub, dataset_name, distance_name, "bp")
  }
}

pcoa_out <- do.call(rbind, all_pcoa)
permanova_terms_out <- do.call(rbind, all_permanova_terms)
permanova_order_out <- do.call(rbind, all_permanova_order)
permdisp_out <- do.call(rbind, all_permdisp)
distance_summary_out <- do.call(rbind, all_distance_summary)
matrix_qc_out <- do.call(rbind, all_matrix_qc)

write.table(
  pcoa_out,
  file = file.path(out_dir, "full60_beta_pcoa_coordinates.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  permanova_terms_out,
  file = file.path(out_dir, "full60_beta_permanova_terms.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  permanova_order_out,
  file = file.path(out_dir, "full60_beta_permanova_order_check.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  permdisp_out,
  file = file.path(out_dir, "full60_beta_permdisp.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  distance_summary_out,
  file = file.path(out_dir, "full60_beta_distance_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  matrix_qc_out,
  file = file.path(out_dir, "full60_beta_matrix_qc.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("PCoA rows =", nrow(pcoa_out), "\n")
cat("PERMANOVA terms rows =", nrow(permanova_terms_out), "\n")
cat("PERMANOVA order-check rows =", nrow(permanova_order_out), "\n")
cat("PERMDISP rows =", nrow(permdisp_out), "\n")
cat("distance summary rows =", nrow(distance_summary_out), "\n")
cat("matrix QC rows =", nrow(matrix_qc_out), "\n")
cat("output dir =", out_dir, "\n")
cat("plot dir =", plot_dir, "\n")
cat("Finished\n")
