#!/usr/bin/env Rscript

project <- Sys.getenv("PHAGEOME_PROJECT")
if (!nzchar(project)) stop("Set PHAGEOME_PROJECT (see config/config.example.sh)")

in_dir <- file.path(project, "reports", "beta_diversity_v3_full_vs_filtered")
pcoa_file <- file.path(in_dir, "full60_beta_pcoa_coordinates.tsv")

plot_dir <- file.path(in_dir, "plots_from_coordinates")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

pcoa <- read.table(
  pcoa_file,
  header = TRUE,
  sep = "\t",
  quote = "",
  comment.char = "",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_cols <- c(
  "sample_id",
  "PCoA1",
  "PCoA2",
  "PCoA1_percent",
  "PCoA2_percent",
  "dataset",
  "identity",
  "feature_set",
  "distance",
  "four_group",
  "salt",
  "bp"
)

missing_cols <- setdiff(required_cols, colnames(pcoa))

if (length(missing_cols) > 0) {
  stop("Missing columns in PCoA table: ", paste(missing_cols, collapse = ", "))
}

plot_one <- function(dat, dataset_name, distance_name, color_factor) {
  color_values <- dat[[color_factor]]

  if (all(is.na(color_values))) {
    stop("All NA color factor: ", color_factor)
  }

  if (color_factor == "four_group") {
    level_order <- c("HSHT", "HSNOR", "LSHT", "LSNOR")
  } else if (color_factor == "salt") {
    level_order <- c("HS", "LS")
  } else if (color_factor == "bp") {
    level_order <- c("HT", "NOR")
  } else {
    level_order <- unique(color_values)
  }

  group_levels <- level_order[level_order %in% unique(color_values)]

  groups <- factor(color_values, levels = group_levels)
  cols <- seq_along(group_levels)
  point_cols <- cols[as.integer(groups)]

  pc1 <- unique(dat$PCoA1_percent)[1]
  pc2 <- unique(dat$PCoA2_percent)[1]

  base_name <- paste0(
    "PCoA_",
    dataset_name,
    "_",
    distance_name,
    "_by_",
    color_factor
  )

  pdf_file <- file.path(plot_dir, paste0(base_name, ".pdf"))
  png_file <- file.path(plot_dir, paste0(base_name, ".png"))

  for (fmt in c("pdf", "png")) {
    if (fmt == "pdf") {
      pdf(pdf_file, width = 6, height = 5)
    } else {
      png(png_file, width = 1800, height = 1500, res = 300)
    }

    plot(
      dat$PCoA1,
      dat$PCoA2,
      col = point_cols,
      pch = 19,
      xlab = sprintf("PCoA1 (%.2f%%)", pc1),
      ylab = sprintf("PCoA2 (%.2f%%)", pc2),
      main = paste(dataset_name, distance_name, "colored by", color_factor)
    )

    legend(
      "topright",
      legend = group_levels,
      col = cols,
      pch = 19,
      bty = "n"
    )

    dev.off()
  }
}

datasets <- unique(pcoa$dataset)
distances <- unique(pcoa$distance)
color_factors <- c("four_group", "salt", "bp")

n_plots <- 0

for (dataset_name in datasets) {
  for (distance_name in distances) {
    dat <- pcoa[
      pcoa$dataset == dataset_name &
        pcoa$distance == distance_name,
    ]

    if (nrow(dat) != 60) {
      stop(
        "Expected 60 PCoA rows for ",
        dataset_name,
        " ",
        distance_name,
        ", got ",
        nrow(dat)
      )
    }

    for (color_factor in color_factors) {
      plot_one(dat, dataset_name, distance_name, color_factor)
      n_plots <- n_plots + 2
    }
  }
}

cat("PCoA input rows =", nrow(pcoa), "\n")
cat("plot files created =", n_plots, "\n")
cat("plot dir =", plot_dir, "\n")
cat("Finished\n")
