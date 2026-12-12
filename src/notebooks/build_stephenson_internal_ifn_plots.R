#!/usr/bin/env Rscript
# Build internal diagnostic IFN UCell boxplots and 2x2 MDS grids for Stephenson
# (canonical 53-sample benchmark release: 43 Covid, 10 Healthy; 415,482 cells).
# Outputs (unnumbered, under plots/internal_diagnostics/):
#   1. Stephenson_IFN_UCell_boxplot_author_LR.pdf
#   2. Stephenson_IFN_UCell_boxplot_author_HR.pdf
#   3. Stephenson_IFN_MDS_2x2_thresh0.05.pdf
#   4. Stephenson_IFN_MDS_2x2_thresh0.10_allCTs.pdf
#   5. Stephenson_IFN_MDS_2x2_thresh0.10_myeloidOnly.pdf

if (basename(getwd()) == "notebooks") setwd("..")
root <- normalizePath(".")
Sys.setenv(PROJECT_ROOT = root)

suppressPackageStartupMessages({
  source("src/utils/load_all_functions.R")
  library(arrow)
  library(digest)
  library(jsonlite)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

# ------------------------------------------------------------------------------
# 1. Load cells.feather, verify SHA256 against manifest.json, and assert exact
#    match with canonical 53-sample benchmark release (analysis_release.rds).
# ------------------------------------------------------------------------------
ucell_root <- file.path(root, "data/derived/stephenson_ucell_cells_20261026")
manifest_path <- file.path(ucell_root, "manifest.json")
cells_path <- file.path(ucell_root, "cells.feather")

stopifnot(file.exists(manifest_path), file.exists(cells_path))
manifest <- jsonlite::fromJSON(manifest_path, simplifyVector = FALSE)
expected_sha256 <- tolower(manifest$files[["cells.feather"]])
actual_sha256 <- tolower(digest::digest(file = cells_path, algo = "sha256"))
if (!identical(actual_sha256, expected_sha256)) {
  stop(sprintf(
    "SHA256 mismatch for cells.feather: expected %s, got %s",
    expected_sha256, actual_sha256
  ))
}
cat(sprintf("Verified cells.feather SHA256: %s\n", actual_sha256))

req_cols <- c("Sample", "Status", "initial_clustering", "full_clustering", "IFN_UCell")
cells_all <- as.data.frame(
  arrow::read_feather(cells_path, col_select = tidyselect::all_of(req_cols))
)
for (col in req_cols[1:4]) {
  cells_all[[col]] <- as.character(cells_all[[col]])
}
stopifnot(
  identical(names(cells_all), req_cols),
  nrow(cells_all) == 418768L,
  length(unique(cells_all$Sample)) == 55L,
  !anyNA(cells_all$Sample),
  !anyNA(cells_all$Status),
  !anyNA(cells_all$initial_clustering),
  !anyNA(cells_all$full_clustering),
  !anyNA(cells_all$IFN_UCell)
)

# Verify canonical 53-sample benchmark release from access_v2/analysis_release.rds
rel <- readRDS(file.path(root, "data/derived/access_v2/analysis_release.rds"))
row_lr <- rel$ledger[rel$ledger$dataset == "Stephenson" & rel$ledger$method_key == "ECODA_authors_LR", ][1, ]
row_hr <- rel$ledger[rel$ledger$dataset == "Stephenson" & rel$ledger$method_key == "ECODA_authors_HR", ][1, ]
bundle_lr <- readRDS(row_lr$artifact_path)[[row_lr$bundle_key]]
bundle_hr <- readRDS(row_hr$artifact_path)[[row_hr$bundle_key]]

ids53 <- sort(names(bundle_lr$labels))
stopifnot(
  length(ids53) == 53L,
  setequal(ids53, names(bundle_hr$labels)),
  !("MH8919226" %in% ids53),
  !("MH8919227" %in% ids53)
)

# Filter to canonical 53 samples (never mutating source files)
cells <- cells_all[cells_all$Sample %in% ids53, , drop = FALSE]
stopifnot(nrow(cells) == 415482L)

sample_meta <- unique(cells[, c("Sample", "Status")])
sample_meta <- sample_meta[match(ids53, sample_meta$Sample), , drop = FALSE]
stopifnot(
  nrow(sample_meta) == 53L,
  identical(sample_meta$Sample, ids53),
  sum(sample_meta$Status == "Covid") == 43L,
  sum(sample_meta$Status == "Healthy") == 10L,
  identical(as.character(sample_meta$Status), as.character(bundle_lr$labels[ids53])),
  identical(as.character(sample_meta$Status), as.character(bundle_hr$labels[ids53]))
)

# Verify exact cell-count CLR equivalence against access_v2 LR & HR bundles
verify_clr_match <- function(cells_df, ct_col, bundle, sample_ids) {
  tab <- table(
    factor(cells_df$Sample, levels = sample_ids),
    cells_df[[ct_col]]
  )
  raw_mat <- as.matrix(unclass(tab))
  clr_mat <- as.matrix(clr(impute_zeros(
    as.data.frame(raw_mat, check.names = FALSE),
    clr_zero_impute_method = "counts_all",
    clr_zero_impute_num = 0.5
  )))
  ref_mat <- as.matrix(bundle$feat_mat[sample_ids, colnames(clr_mat), drop = FALSE])
  max_diff <- max(abs(clr_mat - ref_mat))
  if (!is.finite(max_diff) || max_diff > 1e-10) {
    stop(sprintf("CLR mismatch vs analysis_release.rds for %s (max_diff = %g)", ct_col, max_diff))
  }
  invisible(max_diff)
}

verify_clr_match(cells, "initial_clustering", bundle_lr, ids53)
verify_clr_match(cells, "full_clustering", bundle_hr, ids53)
cat(sprintf(
  "Canonical 53-sample release verified: %d cells (%d Covid, %d Healthy); LR (18 CTs) & HR (49 CTs) exact CLR match.\n",
  nrow(cells), sum(sample_meta$Status == "Covid"), sum(sample_meta$Status == "Healthy")
))

labels53 <- factor(sample_meta$Status, levels = c("Healthy", "Covid"))
names(labels53) <- sample_meta$Sample

status_palette <- c(Covid = "#F8766D", Healthy = "#00BFC4")
out_dir <- file.path(root, "plots/internal_diagnostics")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 2. Grouped Boxplots: Per-sample mean IFN_UCell per cell type (LR & HR)
# ------------------------------------------------------------------------------
build_ifn_boxplot <- function(cells_df, ct_col, title_text, point_size = 1.4, x_text_size = 9) {
  per_sample <- cells_df %>%
    dplyr::group_by(Sample, Status, cell_type = .data[[ct_col]]) %>%
    dplyr::summarise(mean_ifn = mean(IFN_UCell), .groups = "drop")

  ct_order <- per_sample %>%
    dplyr::filter(Status == "Covid") %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(covid_mean = mean(mean_ifn), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(covid_mean)) %>%
    dplyr::pull(cell_type)

  # Include any cell type absent in Covid (none here, defensive)
  missing_cts <- setdiff(unique(per_sample$cell_type), ct_order)
  ct_order <- c(ct_order, sort(missing_cts))

  per_sample$cell_type <- factor(per_sample$cell_type, levels = ct_order)
  per_sample$Status <- factor(per_sample$Status, levels = c("Healthy", "Covid"))

  n_cts <- length(ct_order)
  ref_df <- data.frame(
    y = c(0.05, 0.10),
    lab = c("0.05", "0.10")
  )

  ggplot2::ggplot(per_sample, ggplot2::aes(x = cell_type, y = mean_ifn, fill = Status, color = Status)) +
    ggplot2::geom_hline(
      yintercept = c(0.05, 0.10),
      linetype = "dashed",
      color = c("#666666", "#222222"),
      linewidth = 0.45,
      alpha = 0.85
    ) +
    ggplot2::geom_boxplot(
      outlier.shape = NA,
      width = 0.68,
      position = ggplot2::position_dodge(width = 0.78),
      alpha = 0.35,
      linewidth = 0.45
    ) +
    ggplot2::geom_point(
      position = ggplot2::position_jitterdodge(
        jitter.width = 0.18,
        dodge.width = 0.78,
        seed = 20261204L
      ),
      size = point_size,
      alpha = 0.82
    ) +
    ggplot2::annotate(
      "text",
      x = n_cts + 0.58,
      y = ref_df$y,
      label = ref_df$lab,
      hjust = 0,
      vjust = 0.5,
      size = 3.0,
      fontface = "bold",
      color = c("#555555", "#222222")
    ) +
    ggplot2::scale_fill_manual(values = status_palette, breaks = c("Healthy", "Covid")) +
    ggplot2::scale_color_manual(values = status_palette, breaks = c("Healthy", "Covid")) +
    ggplot2::scale_y_continuous(
      limits = c(0, NA),
      expand = ggplot2::expansion(mult = c(0.02, 0.06))
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(
      title = title_text,
      subtitle = sprintf(
        "Per-sample mean IFN_UCell across %d cell types ordered by Covid mean (n = 53 canonical samples: 43 Covid, 10 Healthy; 415,482 cells); dashed lines at 0.05 & 0.10",
        n_cts
      ),
      x = NULL,
      y = "Per-sample mean IFN_UCell",
      fill = "Status",
      color = "Status"
    ) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_line(color = "grey92", linewidth = 0.3),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1, size = x_text_size),
      axis.text.y = ggplot2::element_text(size = 9.5),
      plot.title = ggplot2::element_text(face = "bold", size = 12.5),
      plot.subtitle = ggplot2::element_text(size = 9.5, color = "grey25"),
      legend.position = "top",
      legend.justification = "left",
      plot.margin = ggplot2::margin(t = 10, r = 34, b = 10, l = 10)
    )
}

p_box_lr <- build_ifn_boxplot(
  cells,
  ct_col = "initial_clustering",
  title_text = "Stephenson IFN_UCell by Cell Type: Author Low-Resolution (initial_clustering)",
  point_size = 1.5,
  x_text_size = 9.5
)
box_lr_path <- file.path(out_dir, "Stephenson_IFN_UCell_boxplot_author_LR.pdf")
ggplot2::ggsave(box_lr_path, plot = p_box_lr, width = 11.5, height = 5.8, device = "pdf")
cat(sprintf("Wrote %s\n", box_lr_path))

p_box_hr <- build_ifn_boxplot(
  cells,
  ct_col = "full_clustering",
  title_text = "Stephenson IFN_UCell by Cell Type: Author High-Resolution (full_clustering)",
  point_size = 1.15,
  x_text_size = 8.2
)
box_hr_path <- file.path(out_dir, "Stephenson_IFN_UCell_boxplot_author_HR.pdf")
ggplot2::ggsave(box_hr_path, plot = p_box_hr, width = 18.5, height = 6.8, device = "pdf")
cat(sprintf("Wrote %s\n", box_hr_path))

# ------------------------------------------------------------------------------
# 3. 2x2 MDS Grids (Mean IFN UCell Euclidean vs *_IFN/*_resting Split CLR)
# ------------------------------------------------------------------------------
compute_complete_mean_ifn <- function(cells_df, ct_col, sample_ids) {
  agg <- cells_df %>%
    dplyr::group_by(Sample, ct = .data[[ct_col]]) %>%
    dplyr::summarise(mean_ifn = mean(IFN_UCell), .groups = "drop")

  all_cts <- sort(unique(cells_df[[ct_col]]))
  mat <- matrix(
    NA_real_,
    nrow = length(sample_ids),
    ncol = length(all_cts),
    dimnames = list(sample_ids, all_cts)
  )
  mat[cbind(match(agg$Sample, sample_ids), match(agg$ct, all_cts))] <- agg$mean_ifn

  keep <- apply(mat, 2, function(x) !anyNA(x) && stats::sd(x) > 0)
  feat_mat <- mat[, keep, drop = FALSE]
  list(
    feat_mat = feat_mat,
    dist_mat = stats::dist(feat_mat, method = "euclidean"),
    n_retained = ncol(feat_mat),
    n_total = ncol(mat)
  )
}

compute_split_clr <- function(cells_df, ct_col, sample_ids, threshold, split_cts = NULL) {
  ct_vals <- cells_df[[ct_col]]
  is_high <- cells_df$IFN_UCell > threshold
  if (is.null(split_cts)) {
    split_labels <- ifelse(is_high, paste0(ct_vals, "_IFN"), paste0(ct_vals, "_resting"))
  } else {
    do_split <- ct_vals %in% split_cts
    split_labels <- ifelse(
      do_split,
      ifelse(is_high, paste0(ct_vals, "_IFN"), paste0(ct_vals, "_resting")),
      ct_vals
    )
  }

  tab <- table(
    factor(cells_df$Sample, levels = sample_ids),
    split_labels
  )
  raw_mat <- as.matrix(unclass(tab))
  raw_mat <- raw_mat[, colSums(raw_mat) > 0, drop = FALSE]

  raw_imp <- impute_zeros(
    as.data.frame(raw_mat, check.names = FALSE),
    clr_zero_impute_method = "counts_all",
    clr_zero_impute_num = 0.5
  )
  feat_mat <- as.matrix(clr(raw_imp))
  rownames(feat_mat) <- sample_ids

  list(
    feat_mat = feat_mat,
    dist_mat = stats::dist(feat_mat, method = "euclidean"),
    n_features = ncol(feat_mat)
  )
}

score_full_space <- function(dist_mat, labels) {
  set.seed(20261204L)
  sc <- calc_sep_score(dist_mat, labels, parallel = 1L)
  list(
    ANOSIM = unname(sc$anosim_score),
    Mod_k3 = unname(sc$mod_knn3_score),
    ARI = unname(sc$cluster_score),
    Sil = unname(sc$sil_score),
    sLISI = unname(sc$lisi_score)
  )
}

build_mds_panel <- function(dist_mat, labels, panel_title, feature_note, metrics) {
  mds_res <- stats::cmdscale(dist_mat, k = 2, eig = TRUE)
  eig <- mds_res$eig
  perc_var <- signif(100 * eig / sum(eig[eig > 0]), 2L)
  lab_x <- paste0("MDS dim1 (", perc_var[1], "%)")
  lab_y <- paste0("MDS dim2 (", perc_var[2], "%)")

  mds_df <- data.frame(
    Dim1 = mds_res$points[, 1],
    Dim2 = mds_res$points[, 2],
    Status = labels,
    stringsAsFactors = FALSE
  )

  subtitle_txt <- sprintf(
    "Full-space: ANOSIM %.3f | Mod_k3 %.3f | ARI %.3f\nSil %.3f | sLISI %.3f  (%s)",
    metrics$ANOSIM, metrics$Mod_k3, metrics$ARI, metrics$Sil, metrics$sLISI, feature_note
  )

  ggplot2::ggplot(mds_df, ggplot2::aes(x = Dim1, y = Dim2, color = Status)) +
    ggplot2::geom_point(size = 2.6, shape = 19, alpha = 0.9) +
    ggplot2::scale_color_manual(values = status_palette, breaks = c("Healthy", "Covid")) +
    ggplot2::labs(
      title = panel_title,
      subtitle = subtitle_txt,
      x = lab_x,
      y = lab_y,
      color = "Status"
    ) +
    ggplot2::theme_classic(base_size = 10.5) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = 11.2),
      plot.subtitle = ggplot2::element_text(size = 8.8, color = "grey25", lineheight = 1.18),
      plot.margin = ggplot2::margin(t = 8, r = 10, b = 8, l = 10)
    )
}

# Precompute shared Col 1 (Mean IFN UCell Euclidean MDS on complete CTs)
mean_lr <- compute_complete_mean_ifn(cells, "initial_clustering", ids53)
mean_hr <- compute_complete_mean_ifn(cells, "full_clustering", ids53)
stopifnot(mean_lr$n_retained == 13L, mean_lr$n_total == 18L)
stopifnot(mean_hr$n_retained == 21L, mean_hr$n_total == 49L)

sc_mean_lr <- score_full_space(mean_lr$dist_mat, labels53)
sc_mean_hr <- score_full_space(mean_hr$dist_mat, labels53)

p_lr_mean <- build_mds_panel(
  mean_lr$dist_mat, labels53,
  panel_title = "Author LR: Mean IFN UCell (Euclidean MDS)",
  feature_note = sprintf("%d/%d complete CTs", mean_lr$n_retained, mean_lr$n_total),
  metrics = sc_mean_lr
)
p_hr_mean <- build_mds_panel(
  mean_hr$dist_mat, labels53,
  panel_title = "Author HR: Mean IFN UCell (Euclidean MDS)",
  feature_note = sprintf("%d/%d complete CTs", mean_hr$n_retained, mean_hr$n_total),
  metrics = sc_mean_hr
)

# Myeloid/DC cell type definitions for Companion B
myeloid_lr <- c("CD14", "CD16", "DCs", "pDC", "Mono_prolif")
myeloid_hr <- c(
  "CD16_mono", "C1_CD16_mono", "CD83_CD14_mono", "DC3", "DC2",
  "Mono_prolif", "CD14_mono", "DC_prolif", "ASDC", "DC1", "pDC"
)
stopifnot(
  all(myeloid_lr %in% unique(cells$initial_clustering)),
  all(myeloid_hr %in% unique(cells$full_clustering)),
  length(myeloid_hr) == 11L
)

metrics_log <- list(
  data.frame(
    variant = "Shared Col1",
    resolution = "LR",
    representation = "Mean IFN UCell (13/18 complete CTs)",
    n_features = mean_lr$n_retained,
    ANOSIM = sc_mean_lr$ANOSIM, Mod_k3 = sc_mean_lr$Mod_k3,
    ARI = sc_mean_lr$ARI, Sil = sc_mean_lr$Sil, sLISI = sc_mean_lr$sLISI,
    stringsAsFactors = FALSE
  ),
  data.frame(
    variant = "Shared Col1",
    resolution = "HR",
    representation = "Mean IFN UCell (21/49 complete CTs)",
    n_features = mean_hr$n_retained,
    ANOSIM = sc_mean_hr$ANOSIM, Mod_k3 = sc_mean_hr$Mod_k3,
    ARI = sc_mean_hr$ARI, Sil = sc_mean_hr$Sil, sLISI = sc_mean_hr$sLISI,
    stringsAsFactors = FALSE
  )
)

build_and_save_mds_2x2 <- function(
  filename,
  threshold,
  split_cts_lr,
  split_cts_hr,
  variant_label,
  grid_title,
  grid_subtitle
) {
  split_lr <- compute_split_clr(cells, "initial_clustering", ids53, threshold, split_cts_lr)
  split_hr <- compute_split_clr(cells, "full_clustering", ids53, threshold, split_cts_hr)

  sc_split_lr <- score_full_space(split_lr$dist_mat, labels53)
  sc_split_hr <- score_full_space(split_hr$dist_mat, labels53)

  p_lr_split <- build_mds_panel(
    split_lr$dist_mat, labels53,
    panel_title = sprintf("Author LR: %s CLR/Aitchison MDS", variant_label),
    feature_note = sprintf("%d features, raw+0.5 CLR", split_lr$n_features),
    metrics = sc_split_lr
  )
  p_hr_split <- build_mds_panel(
    split_hr$dist_mat, labels53,
    panel_title = sprintf("Author HR: %s CLR/Aitchison MDS", variant_label),
    feature_note = sprintf("%d features, raw+0.5 CLR", split_hr$n_features),
    metrics = sc_split_hr
  )

  grid_plot <- (p_lr_mean | p_lr_split) / (p_hr_mean | p_hr_split) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(
      title = grid_title,
      subtitle = grid_subtitle,
      caption = "Metrics shown in each panel are computed in full distance space (not 2D MDS projection). Canonical Stephenson 53-sample release (43 Covid, 10 Healthy; 415,482 cells).",
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 13.5, hjust = 0),
        plot.subtitle = ggplot2::element_text(size = 10, color = "grey25", hjust = 0),
        plot.caption = ggplot2::element_text(size = 8.5, color = "grey40", hjust = 0),
        legend.position = "bottom",
        legend.text = ggplot2::element_text(size = 10),
        legend.title = ggplot2::element_text(size = 10, face = "bold")
      )
    ) &
    ggplot2::theme(legend.position = "bottom")

  out_path <- file.path(out_dir, filename)
  ggplot2::ggsave(out_path, plot = grid_plot, width = 12.0, height = 9.6, device = "pdf")
  cat(sprintf("Wrote %s\n", out_path))

  rbind(
    data.frame(
      variant = filename, resolution = "LR", representation = variant_label,
      n_features = split_lr$n_features,
      ANOSIM = sc_split_lr$ANOSIM, Mod_k3 = sc_split_lr$Mod_k3,
      ARI = sc_split_lr$ARI, Sil = sc_split_lr$Sil, sLISI = sc_split_lr$sLISI,
      stringsAsFactors = FALSE
    ),
    data.frame(
      variant = filename, resolution = "HR", representation = variant_label,
      n_features = split_hr$n_features,
      ANOSIM = sc_split_hr$ANOSIM, Mod_k3 = sc_split_hr$Mod_k3,
      ARI = sc_split_hr$ARI, Sil = sc_split_hr$Sil, sLISI = sc_split_hr$sLISI,
      stringsAsFactors = FALSE
    )
  )
}

metrics_log[[3]] <- build_and_save_mds_2x2(
  filename = "Stephenson_IFN_MDS_2x2_thresh0.05.pdf",
  threshold = 0.05,
  split_cts_lr = NULL,
  split_cts_hr = NULL,
  variant_label = "Split (t>0.05, all CTs)",
  grid_title = "Stephenson IFN UCell MDS Comparison: Threshold > 0.05 (All Cell Types)",
  grid_subtitle = "Row 1: Author LR (initial_clustering) | Row 2: Author HR (full_clustering) | Col 1: Mean IFN UCell | Col 2: *_IFN / *_resting CLR"
)

metrics_log[[4]] <- build_and_save_mds_2x2(
  filename = "Stephenson_IFN_MDS_2x2_thresh0.10_allCTs.pdf",
  threshold = 0.10,
  split_cts_lr = NULL,
  split_cts_hr = NULL,
  variant_label = "Split (t>0.10, all CTs)",
  grid_title = "Stephenson IFN UCell MDS Comparison: Threshold > 0.10 (All Cell Types)",
  grid_subtitle = "Row 1: Author LR (initial_clustering) | Row 2: Author HR (full_clustering) | Col 1: Mean IFN UCell | Col 2: *_IFN / *_resting CLR"
)

metrics_log[[5]] <- build_and_save_mds_2x2(
  filename = "Stephenson_IFN_MDS_2x2_thresh0.10_myeloidOnly.pdf",
  threshold = 0.10,
  split_cts_lr = myeloid_lr,
  split_cts_hr = myeloid_hr,
  variant_label = "Split (t>0.10, myeloid/DC)",
  grid_title = "Stephenson IFN UCell MDS Comparison: Threshold > 0.10 (Myeloid/DC Split Only)",
  grid_subtitle = "Row 1: Author LR (5 myeloid/DC CTs split) | Row 2: Author HR (11 myeloid/DC CTs split) | Col 1: Mean IFN UCell | Col 2: *_IFN / *_resting CLR"
)

summary_df <- do.call(rbind, metrics_log)
cat("\n=== Full-Space Separation Metrics Summary ===\n")
print(summary_df, row.names = FALSE, digits = 3)
