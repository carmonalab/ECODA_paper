#!/usr/bin/env Rscript
# Build Supplementary Figure 18: Capturing cell-intrinsic transcriptional states
# within compositional frameworks (Stephenson COVID-19 cohort; canonical 53 samples:
# 43 Covid, 10 Healthy; 415,482 cells).
#
# Outputs:
#   - plots/Supp_fig_18_Stephenson_IFN_cell_states.pdf (vector PDF)
#   - plots/internal_diagnostics/docx_media/Supp_fig_18_Stephenson_IFN_cell_states.png (300 dpi PNG)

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
# 1. Verify cells.feather SHA256 and align to canonical 53-sample release
# ------------------------------------------------------------------------------
ucell_root <- file.path(root, "data/derived/stephenson_ucell_cells_20261026")
manifest_path <- file.path(ucell_root, "manifest.json")
cells_path <- file.path(ucell_root, "cells.feather")
stopifnot(file.exists(manifest_path), file.exists(cells_path))

manifest <- jsonlite::fromJSON(manifest_path, simplifyVector = FALSE)
expected_sha256 <- tolower(manifest$files[["cells.feather"]])
actual_sha256 <- tolower(digest::digest(file = cells_path, algo = "sha256"))
if (!identical(actual_sha256, expected_sha256)) {
  stop(sprintf("SHA256 mismatch for cells.feather: expected %s, got %s", expected_sha256, actual_sha256))
}

req_cols <- c("Sample", "Status", "initial_clustering", "IFN_UCell")
cells_all <- as.data.frame(
  arrow::read_feather(cells_path, col_select = tidyselect::all_of(req_cols))
)
for (col in req_cols[1:3]) cells_all[[col]] <- as.character(cells_all[[col]])
stopifnot(
  nrow(cells_all) == 418768L,
  length(unique(cells_all$Sample)) == 55L,
  !anyNA(cells_all$IFN_UCell)
)

rel <- readRDS(file.path(root, "data/derived/access_v2/analysis_release.rds"))
row_mrvi <- rel$ledger[
  rel$ledger$dataset == "Stephenson" &
    rel$ledger$view == "benchmark_analysis" &
    rel$ledger$method_key == "MrVI_hvg2000",
][1, ]
row_lr <- rel$ledger[
  rel$ledger$dataset == "Stephenson" &
    rel$ledger$view == "benchmark_analysis" &
    rel$ledger$method_key == "ECODA_authors_LR",
][1, ]
stopifnot(nrow(row_mrvi) == 1L, nrow(row_lr) == 1L)

bundle_mrvi <- readRDS(row_mrvi$artifact_path)[[row_mrvi$bundle_key]]
bundle_lr <- readRDS(row_lr$artifact_path)[[row_lr$bundle_key]]

ids53 <- sort(names(bundle_lr$labels))
mrvi_mat <- as.matrix(bundle_mrvi$dist_mat)
stopifnot(
  length(ids53) == 53L,
  identical(rownames(mrvi_mat), colnames(mrvi_mat)),
  setequal(ids53, rownames(mrvi_mat))
)

cells <- cells_all[cells_all$Sample %in% ids53, , drop = FALSE]
stopifnot(nrow(cells) == 415482L)

sample_meta <- unique(cells[, c("Sample", "Status")])
sample_meta <- sample_meta[match(ids53, sample_meta$Sample), , drop = FALSE]
stopifnot(
  nrow(sample_meta) == 53L,
  identical(sample_meta$Sample, ids53),
  sum(sample_meta$Status == "Covid") == 43L,
  sum(sample_meta$Status == "Healthy") == 10L,
  identical(as.character(sample_meta$Status), as.character(bundle_lr$labels[ids53]))
)

labels53 <- factor(sample_meta$Status, levels = c("Covid", "Healthy"))
names(labels53) <- sample_meta$Sample

# Align MrVI and ECODA_LR distance matrices to exact ids53 ordering
align_dist <- function(d, sample_ids) {
  m <- as.matrix(d)
  m <- m[sample_ids, sample_ids, drop = FALSE]
  stats::as.dist(m)
}

dist_mrvi <- align_dist(bundle_mrvi$dist_mat, ids53)

# Recompute ECODA_LR from cells and assert exact equivalence to access_v2 bundle
tab_lr <- table(factor(cells$Sample, levels = ids53), cells$initial_clustering)
raw_lr <- as.matrix(unclass(tab_lr))
clr_lr <- as.matrix(clr(impute_zeros(
  as.data.frame(raw_lr, check.names = FALSE),
  clr_zero_impute_method = "counts_all",
  clr_zero_impute_num = 0.5
)))
rownames(clr_lr) <- ids53
ref_lr <- as.matrix(bundle_lr$feat_mat[ids53, colnames(clr_lr), drop = FALSE])
stopifnot(max(abs(clr_lr - ref_lr)) < 1e-10)
dist_lr <- stats::dist(clr_lr, method = "euclidean")

# Compute ECODA_LR_IFN: strict IFN_UCell > 0.05 split across all 18 LR CTs
split_labels <- ifelse(
  cells$IFN_UCell > 0.05,
  paste0(cells$initial_clustering, "_IFN"),
  paste0(cells$initial_clustering, "_resting")
)
tab_ifn <- table(factor(cells$Sample, levels = ids53), split_labels)
raw_ifn <- as.matrix(unclass(tab_ifn))
raw_ifn <- raw_ifn[, colSums(raw_ifn) > 0, drop = FALSE]
clr_ifn <- as.matrix(clr(impute_zeros(
  as.data.frame(raw_ifn, check.names = FALSE),
  clr_zero_impute_method = "counts_all",
  clr_zero_impute_num = 0.5
)))
rownames(clr_ifn) <- ids53
dist_ifn <- stats::dist(clr_ifn, method = "euclidean")

# ------------------------------------------------------------------------------
# 2. Compute exact full-space separation metrics via calc_sep_score()
# ------------------------------------------------------------------------------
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

sc_mrvi <- score_full_space(dist_mrvi, labels53)
sc_lr <- score_full_space(dist_lr, labels53)
sc_ifn <- score_full_space(dist_ifn, labels53)

metrics_tbl <- rbind(
  data.frame(Method = "MrVI", n_feat = NA_integer_, as.data.frame(sc_mrvi)),
  data.frame(Method = "ECODA_LR", n_feat = ncol(clr_lr), as.data.frame(sc_lr)),
  data.frame(Method = "ECODA_LR_IFN", n_feat = ncol(clr_ifn), as.data.frame(sc_ifn))
)
cat("\n=== Supplementary Figure 18 Full-Space Metrics (Stephenson n = 53) ===\n")
print(metrics_tbl, row.names = FALSE, digits = 4)

# ------------------------------------------------------------------------------
# 3. Build Row 1: 3 equal-aspect MDS panels styled identically to Supp_fig_12
# ------------------------------------------------------------------------------
status_palette <- c(Covid = "#F8766D", Healthy = "#00BFC4")

build_mds_panel <- function(dist_mat, labels, panel_title, metrics) {
  mds_res <- stats::cmdscale(dist_mat, k = 2, eig = TRUE)
  eig <- mds_res$eig
  perc_var <- signif(100 * eig / sum(eig[eig > 0]), 2L)
  lab_x <- paste0("MDS dim1 (", perc_var[1], "%)")
  lab_y <- paste0("MDS dim2 (", perc_var[2], "%)")

  mds_df <- data.frame(
    Dim1 = mds_res$points[, 1],
    Dim2 = mds_res$points[, 2],
    Status = factor(as.character(labels), levels = c("Healthy", "Covid")),
    stringsAsFactors = FALSE
  )

  subtitle_txt <- sprintf(
    "ANOSIM %.3f | Mod_k3 %.3f | ARI %.3f\nSil %.3f | sLISI %.3f",
    metrics$ANOSIM, metrics$Mod_k3, metrics$ARI, metrics$Sil, metrics$sLISI
  )

  ggplot2::ggplot(mds_df, ggplot2::aes(x = Dim1, y = Dim2, color = Status)) +
    ggplot2::geom_point(size = 2.6, shape = 19) +
    ggplot2::coord_equal() +
    ggplot2::scale_color_manual(values = status_palette, breaks = c("Healthy", "Covid")) +
    ggplot2::labs(
      title = panel_title,
      subtitle = subtitle_txt,
      x = lab_x,
      y = lab_y,
      color = "Status"
    ) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = 12, hjust = 0),
      plot.subtitle = ggplot2::element_text(size = 8.8, color = "grey25", lineheight = 1.15, hjust = 0),
      plot.margin = ggplot2::margin(t = 6, r = 10, b = 8, l = 10)
    )
}

p_mrvi <- build_mds_panel(dist_mrvi, labels53, "MrVI", sc_mrvi)
p_lr <- build_mds_panel(dist_lr, labels53, "ECODA_LR", sc_lr)
p_ifn <- build_mds_panel(dist_ifn, labels53, "ECODA_LR_IFN", sc_ifn)

# ------------------------------------------------------------------------------
# 4. Build Row 2: Grouped sample-level IFN_UCell boxplot (18 LR CTs, NO title/subtitle,
#    ONLY the 0.05 dashed line)
# ------------------------------------------------------------------------------
per_sample <- cells %>%
  dplyr::group_by(Sample, Status, cell_type = initial_clustering) %>%
  dplyr::summarise(mean_ifn = mean(IFN_UCell), .groups = "drop")

ct_order <- per_sample %>%
  dplyr::filter(Status == "Covid") %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(covid_mean = mean(mean_ifn), .groups = "drop") %>%
  dplyr::arrange(dplyr::desc(covid_mean)) %>%
  dplyr::pull(cell_type)

missing_cts <- setdiff(unique(per_sample$cell_type), ct_order)
ct_order <- c(ct_order, sort(missing_cts))

per_sample$cell_type <- factor(per_sample$cell_type, levels = ct_order)
per_sample$Status <- factor(per_sample$Status, levels = c("Healthy", "Covid"))
n_cts <- length(ct_order)

p_box <- ggplot2::ggplot(per_sample, ggplot2::aes(x = cell_type, y = mean_ifn, fill = Status, color = Status)) +
  ggplot2::geom_hline(
    yintercept = 0.05,
    linetype = "dashed",
    color = "#444444",
    linewidth = 0.5,
    alpha = 0.9
  ) +
  ggplot2::geom_boxplot(
    outlier.shape = NA,
    width = 0.68,
    position = ggplot2::position_dodge(width = 0.78),
    alpha = 0.35,
    linewidth = 0.45,
    show.legend = FALSE
  ) +
  ggplot2::geom_point(
    position = ggplot2::position_jitterdodge(
      jitter.width = 0.18,
      dodge.width = 0.78,
      seed = 20261204L
    ),
    size = 1.5,
    alpha = 0.85,
    show.legend = FALSE
  ) +
  ggplot2::annotate(
    "text",
    x = n_cts + 0.58,
    y = 0.05,
    label = "0.05",
    hjust = 0,
    vjust = 0.5,
    size = 3.1,
    fontface = "bold",
    color = "#444444"
  ) +
  ggplot2::scale_fill_manual(values = status_palette, breaks = c("Healthy", "Covid")) +
  ggplot2::scale_color_manual(values = status_palette, breaks = c("Healthy", "Covid")) +
  ggplot2::scale_y_continuous(
    limits = c(0, NA),
    expand = ggplot2::expansion(mult = c(0.02, 0.06))
  ) +
  ggplot2::coord_cartesian(clip = "off") +
  ggplot2::labs(
    x = NULL,
    y = "Per-sample mean IFN_UCell",
    fill = "Status",
    color = "Status"
  ) +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(
    panel.grid.major.y = ggplot2::element_line(color = "grey92", linewidth = 0.3),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1, size = 9.5),
    axis.text.y = ggplot2::element_text(size = 9.5),
    plot.margin = ggplot2::margin(t = 12, r = 34, b = 6, l = 10)
  )

# ------------------------------------------------------------------------------
# 5. Compose Row 1 (3 equal-aspect MDS) + Row 2 (boxplot) + single shared legend
# ------------------------------------------------------------------------------
row1 <- (p_mrvi | p_lr | p_ifn) + patchwork::plot_layout(widths = c(1, 1, 1))
fig <- (row1 / p_box) +
  patchwork::plot_layout(heights = c(1.0, 1.15), guides = "collect") &
  ggplot2::theme(
    legend.position = "bottom",
    legend.title = ggplot2::element_text(size = 10.5, face = "bold"),
    legend.text = ggplot2::element_text(size = 10),
    legend.margin = ggplot2::margin(t = 2, b = 2)
  )

pdf_path <- file.path(root, "plots/Supp_fig_18_Stephenson_IFN_cell_states.pdf")
png_dir <- file.path(root, "plots/internal_diagnostics/docx_media")
dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
png_path <- file.path(png_dir, "Supp_fig_18_Stephenson_IFN_cell_states.png")

fig_w <- 11.5
fig_h <- 8.2

ggplot2::ggsave(pdf_path, plot = fig, width = fig_w, height = fig_h, device = "pdf")
ggplot2::ggsave(png_path, plot = fig, width = fig_w, height = fig_h, dpi = 300, bg = "white", device = "png")

cat(sprintf("Wrote %s\n", pdf_path))
cat(sprintf("Wrote %s\n", png_path))
