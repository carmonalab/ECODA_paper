#!/usr/bin/env Rscript
# Build Supplementary Figure 36: Excluded Lung multi-batch cohort (n = 80, 6 batches)
# 3 x 3 layout:
#   - Slots 1-7: Batch-corrected MDS colored by biological group ONLY (LUAD, LUSC, NSCLC)
#     for the 7 methods (ECODA_authors [CT-drop |ΔCLR| >= 2], ECODA_Leiden,
#     Pseudobulk, GloScope, MrVI, PILOT, QOT — NO limma for ECODA, NO Harmony + CT-drop)
#   - Slot 8: Biological ANOSIM barplot across the 7 methods in Figure 5B's harmonized
#     order & hex colors, ylim = c(-0.08, 0.20), dashed reference lines at y = 0 & y = 0.15
#   - Slot 9: Shared biological-group legend + compact cohort subtitle

if (basename(getwd()) == "notebooks") setwd("..")
root <- normalizePath(".", mustWork = TRUE)

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(cowplot)
  library(arrow)
  library(vegan)
  library(grid)
  library(tibble)
})

source("src/utils/load_all_functions.R")
source("src/utils/analysis_release.R")
source("src/utils/evaluation_scores.R")
source("src/utils/batch_effect_analysis.R")

set.seed(42)
options(mc.cores = 1L)

check_local_sidecar <- function(path) {
  path <- normalizePath(path, mustWork = TRUE)
  sc <- paste0(path, ".md5")
  stopifnot(file.exists(sc))
  fields <- list()
  for (ln in readLines(sc, warn = FALSE)) {
    p <- strsplit(ln, "=", fixed = TRUE)[[1L]]
    if (length(p) >= 2L) fields[[p[[1L]]]] <- paste(p[-1L], collapse = "=")
  }
  stopifnot(
    identical(tolower(fields$MD5), tolower(unname(tools::md5sum(path)))),
    identical(as.character(fields$SIZE), as.character(file.info(path)$size)),
    identical(basename(fields$PATH), basename(path))
  )
  path
}

# Exact BECM CT-drop screen + drop functions (matching notebooks/batch_effect_ECODA_becm_comparison.rmd)
becm_screen <- function(clr, batch) {
  stopifnot(
    is.matrix(clr), is.numeric(clr), all(is.finite(clr)),
    nrow(clr) == length(batch), ncol(clr) >= 1L, !anyNA(batch), all(nzchar(trimws(batch))),
    !is.null(rownames(clr)), all(nzchar(trimws(rownames(clr)))), !anyDuplicated(rownames(clr)),
    !is.null(colnames(clr)), all(nzchar(trimws(colnames(clr)))), !anyDuplicated(colnames(clr))
  )
  group <- factor(batch)
  stopifnot(nlevels(group) >= 2L, all(table(group) >= 2L))
  rows <- lapply(seq_len(ncol(clr)), function(j) {
    y <- clr[, j]
    constant <- length(unique(y)) == 1L
    value <- if (constant) {
      list(statistic = 0, p.value = 1)
    } else if (nlevels(group) == 2L) {
      stats::wilcox.test(y ~ group, exact = FALSE, correct = TRUE)
    } else {
      stats::kruskal.test(y ~ group)
    }
    medians <- tapply(y, group, stats::median)
    data.frame(
      cell_type = colnames(clr)[j],
      p = value$p.value,
      statistic = unname(value$statistic),
      median_clr_range = max(medians) - min(medians),
      stringsAsFactors = FALSE
    )
  })
  result <- do.call(rbind, rows)
  result$p_bh <- stats::p.adjust(result$p, "BH")
  stopifnot(all(is.finite(result$p)), all(is.finite(result$p_bh)))
  result
}

becm_drop <- function(clr, screen, cutoff = 2.0) {
  stopifnot(identical(colnames(clr), screen$cell_type))
  significant <- screen$p_bh < 0.05
  remove_diff <- significant & screen$median_clr_range >= cutoff
  keep <- !remove_diff
  features <- clr[, keep, drop = FALSE]
  if (sum(keep) >= 2L) features <- features - rowMeans(features)
  stopifnot(sum(keep) >= 2L)
  list(
    feat_mat = features,
    dist_mat = stats::dist(features),
    n_initial = ncol(clr),
    n_significant = sum(significant),
    n_dropped = sum(!keep),
    n_remaining = sum(keep)
  )
}

calc_anosim_fast <- function(dist_obj, labels) {
  grp <- factor(labels)
  stopifnot(inherits(dist_obj, "dist"), length(labels) == attr(dist_obj, "Size"), nlevels(grp) >= 2L)
  unname(vegan::anosim(dist_obj, grp, permutations = 0, parallel = 1)$statistic)
}

message("=== Step 1: Load authoritative 80-sample Lung composition & compute CT-drop (|ΔCLR| >= 2) ===")
lung_dir <- "data/derived/lung_ctdrop_20261204"
comp_path <- check_local_sidecar(file.path(lung_dir, "Lung_batch_effect_uncorrected_final_composition.rds"))
meta_path <- check_local_sidecar(file.path(lung_dir, "Lung_sample_metadata.feather"))

comp_obj <- readRDS(comp_path)
meta_df <- as.data.frame(arrow::read_feather(meta_path), stringsAsFactors = FALSE)
stopifnot(
  "ECODA_authors_HR" %in% names(comp_obj),
  nrow(meta_df) == 80L,
  all(c("Sample", "disease", "dataset") %in% names(meta_df)),
  !anyDuplicated(meta_df$Sample)
)
rownames(meta_df) <- as.character(meta_df$Sample)
ids <- as.character(meta_df$Sample)

auth <- comp_obj$ECODA_authors_HR
clr_mat <- as.matrix(auth$feat_mat)[ids, , drop = FALSE]
storage.mode(clr_mat) <- "double"

batch_vec <- as.character(meta_df[ids, "dataset"])
bio_vec <- as.character(meta_df[ids, "disease"])

screen_df <- becm_screen(clr_mat, batch_vec)
ctdrop_res <- becm_drop(clr_mat, screen_df, cutoff = 2.0)

bio_anosim_ctdrop <- calc_anosim_fast(ctdrop_res$dist_mat, bio_vec)
bat_anosim_ctdrop <- calc_anosim_fast(ctdrop_res$dist_mat, batch_vec)
message(sprintf(
  "Lung ECODA_authors CT-drop (|ΔCLR| >= 2): %d/%d dropped (%d kept) | bio ANOSIM = %+.4f | batch ANOSIM = %+.4f",
  ctdrop_res$n_dropped, ctdrop_res$n_initial, ctdrop_res$n_remaining,
  bio_anosim_ctdrop, bat_anosim_ctdrop
))
stopifnot(
  ctdrop_res$n_initial == 44L,
  ctdrop_res$n_dropped == 28L,
  ctdrop_res$n_remaining == 16L,
  abs(bio_anosim_ctdrop - 0.0467) < 0.001
)

# Save CT-drop score record for reuse by internal ANOSIM overview script
write.csv(
  data.frame(
    dataset = "Lung",
    method_id = "ECODA_authors_sigdiff_ctdrop_2",
    method_label = "ECODA_authors",
    n_samples = length(ids),
    n_initial = ctdrop_res$n_initial,
    n_significant = ctdrop_res$n_significant,
    n_dropped = ctdrop_res$n_dropped,
    n_remaining = ctdrop_res$n_remaining,
    biological_anosim = bio_anosim_ctdrop,
    batch_anosim = bat_anosim_ctdrop,
    stringsAsFactors = FALSE
  ),
  file.path(lung_dir, "lung_ctdrop_scores.csv"),
  row.names = FALSE
)

message("=== Step 2: Load the other 6 corrected Lung distance matrices from local batch_analysis_release.rds ===")
release_path <- normalizePath("data/derived/batch_access_v2/batch_analysis_release.rds", mustWork = TRUE)
release_md5 <- unname(tools::md5sum(release_path))
ctrl_cor <- read_batch_release_control(release_path, release_md5, "batch_effect_corrected")
cor_lung <- load_batch_release_dataset(ctrl_cor, "Lung")
stopifnot(
  length(cor_lung$sample_ids) == 80L,
  setequal(cor_lung$sample_ids, ids)
)

# Attach CT-drop distance matrix and assemble all 7 corrected methods
dist_map <- list(
  "ECODA_authors" = ctdrop_res$dist_mat,
  "ECODA_Leiden" = stats::as.dist(as.matrix(cor_lung$methods[["ecoda_unsupervised_harmony"]]$dist_mat)[ids, ids, drop = FALSE]),
  "Pseudobulk" = stats::as.dist(as.matrix(cor_lung$methods[["Pseudobulk_hvg2000"]]$dist_mat)[ids, ids, drop = FALSE]),
  "GloScope" = stats::as.dist(as.matrix(cor_lung$methods[["GloScope_hvg2000_pcadims30"]]$dist_mat)[ids, ids, drop = FALSE]),
  "MrVI" = stats::as.dist(as.matrix(cor_lung$methods[["MrVI_hvg2000"]]$dist_mat)[ids, ids, drop = FALSE]),
  "PILOT" = stats::as.dist(as.matrix(cor_lung$methods[["PILOT_hvg2000"]]$dist_mat)[ids, ids, drop = FALSE]),
  "QOT" = stats::as.dist(as.matrix(cor_lung$methods[["QOT_hvg2000"]]$dist_mat)[ids, ids, drop = FALSE])
)

# Verify biological ANOSIM across all 7 methods
anosim_vec <- vapply(dist_map, function(d) calc_anosim_fast(d, bio_vec), numeric(1))
cat("\n=== Lung Corrected Biological ANOSIM (7 Methods, n = 80) ===\n")
print(round(anosim_vec, 4))

# MDS panel order (Slots 1-7)
mds_order <- c(
  "ECODA_authors",
  "ECODA_Leiden",
  "Pseudobulk",
  "GloScope",
  "MrVI",
  "PILOT",
  "QOT"
)

# Harmonized Figure 5B order & hex colors for Slot 8 barplot
fig5b_order <- c(
  "ECODA_authors",
  "ECODA_Leiden",
  "MrVI",
  "GloScope",
  "Pseudobulk",
  "QOT",
  "PILOT"
)
fig5b_pal <- setNames(
  c("#1B9E77", "#0072B2", "#E69F00", "#56B4E9", "#D55E00", "#CC79A7", "#4D4D4D"),
  fig5b_order
)

# Biological group factor & palette (matching Supp_fig_30_BatchMDS_Lupus_PBMC.pdf hue_pal)
bio_levels_raw <- c(
  "lung adenocarcinoma",
  "squamous cell lung carcinoma",
  "non-small cell lung carcinoma"
)
stopifnot(setequal(unique(bio_vec), bio_levels_raw))
bio_legend_labels <- c(
  "lung adenocarcinoma",
  "squamous cell lung carcinoma",
  "non-small cell lung carcinoma"
)
bio_fac <- factor(bio_vec, levels = bio_levels_raw)
bio_pal <- setNames(scales::hue_pal()(length(bio_levels_raw)), bio_levels_raw)

compute_mds_coords <- function(dist_obj, sample_ids) {
  d <- as.matrix(dist_obj)[sample_ids, sample_ids, drop = FALSE]
  res <- stats::cmdscale(stats::as.dist(d), k = 2, eig = TRUE)
  eig <- res$eig
  pos <- sum(eig[eig > 0])
  pct <- if (pos > 0) signif(100 * eig[1:2] / pos, 2L) else c(0, 0)
  pts <- res$points
  if (ncol(pts) < 2L) pts <- cbind(pts, 0)
  list(
    coords = data.frame(Sample = sample_ids, MDS1 = pts[, 1], MDS2 = pts[, 2], stringsAsFactors = FALSE),
    pct = pct
  )
}

make_mds_slot <- function(method_name, dist_obj) {
  mds_res <- compute_mds_coords(dist_obj, ids)
  df <- cbind(mds_res$coords, Group = bio_fac)
  xr <- range(df$MDS1)
  yr <- range(df$MDS2)
  padx <- if (diff(xr) > 0) diff(xr) * 0.08 else 0.5
  pady <- if (diff(yr) > 0) diff(yr) * 0.08 else 0.5

  ggplot(df, aes(x = MDS1, y = MDS2, colour = Group)) +
    geom_point(size = 2.3, alpha = 0.88) +
    scale_colour_manual(values = bio_pal, drop = FALSE) +
    coord_cartesian(xlim = c(xr[1] - padx, xr[2] + padx), ylim = c(yr[1] - pady, yr[2] + pady)) +
    labs(
      title = method_name,
      x = paste0("Dim1 (", mds_res$pct[1], "%)"),
      y = paste0("Dim2 (", mds_res$pct[2], "%)")
    ) +
    theme_classic(base_size = 11.5) +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 12, face = "bold", hjust = 0.5, margin = margin(b = 5)),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_text(size = 10.5, colour = "grey25"),
      panel.border = element_rect(colour = "grey80", fill = NA, linewidth = 0.4),
      plot.margin = margin(6, 8, 6, 8)
    )
}

mds_slots <- lapply(mds_order, function(m) make_mds_slot(m, dist_map[[m]]))

# Slot 8: Biological ANOSIM barplot across 7 methods in Figure 5B harmonized order & hex colors
bar_df <- data.frame(
  method = factor(fig5b_order, levels = fig5b_order),
  anosim = unname(anosim_vec[fig5b_order]),
  stringsAsFactors = FALSE
)
bar_df$label <- sprintf("%+.3f", bar_df$anosim)
bar_df$vjust <- ifelse(bar_df$anosim >= 0, -0.45, 1.35)

slot8_bar <- ggplot(bar_df, aes(x = method, y = anosim, fill = method)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.45) +
  geom_hline(yintercept = 0.15, linetype = "dashed", colour = "#B2182B", linewidth = 0.65) +
  geom_col(width = 0.68, colour = "grey25", linewidth = 0.25) +
  geom_text(aes(label = label, vjust = vjust), size = 2.9, colour = "grey15") +
  annotate(
    "text",
    x = 7.45, y = 0.159,
    label = "Inclusion threshold: 0.15",
    hjust = 1, vjust = 0,
    size = 3.2, fontface = "bold", colour = "#B2182B"
  ) +
  scale_fill_manual(values = fig5b_pal, drop = FALSE) +
  coord_cartesian(ylim = c(-0.08, 0.20), clip = "off") +
  scale_y_continuous(breaks = c(-0.05, 0, 0.05, 0.10, 0.15, 0.20)) +
  labs(
    title = "Biological separation (ANOSIM)",
    x = NULL,
    y = "ANOSIM R"
  ) +
  theme_classic(base_size = 11.5) +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5, margin = margin(b = 5)),
    axis.text.x = element_text(angle = 38, hjust = 1, size = 9.2, colour = "grey15"),
    axis.text.y = element_text(size = 9.5, colour = "grey20"),
    axis.title.y = element_text(size = 10.5, colour = "grey20"),
    panel.border = element_rect(colour = "grey80", fill = NA, linewidth = 0.4),
    plot.margin = margin(6, 10, 6, 8)
  )

# Slot 9: Shared biological-group legend + compact cohort subtitle
leg_dummy <- ggplot(
  data.frame(x = seq_along(bio_levels_raw), y = 1, g = factor(bio_levels_raw, levels = bio_levels_raw)),
  aes(x, y, colour = g)
) +
  geom_point(size = 4.2) +
  scale_colour_manual(
    values = bio_pal,
    labels = bio_legend_labels,
    name = "Groups",
    drop = FALSE
  ) +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 12.5, face = "bold", margin = margin(b = 6)),
    legend.text = element_text(size = 11),
    legend.key.height = grid::unit(6.5, "mm"),
    legend.spacing.y = grid::unit(2.5, "mm")
  )
leg_grob <- cowplot::get_legend(leg_dummy)

slot9_panel <- cowplot::ggdraw() +
  cowplot::draw_grob(leg_grob, x = 0.06, y = 0.20, width = 0.88, height = 0.60)

# Assemble 3 x 3 patchwork (wrap slot8_bar in ggdraw so its angled x-axis labels
# do not push QOT's Dim1 axis title downward)
fig36 <- patchwork::wrap_plots(
  mds_slots[[1]], mds_slots[[2]], mds_slots[[3]],
  mds_slots[[4]], mds_slots[[5]], mds_slots[[6]],
  mds_slots[[7]], cowplot::ggdraw(slot8_bar), slot9_panel,
  ncol = 3, nrow = 3
) +
  patchwork::plot_annotation(
    title = "Salcher",
    theme = theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5, margin = margin(t = 4, b = 8))
    )
  )

dir.create("plots", recursive = TRUE, showWarnings = FALSE)
out_pdf <- file.path("plots", "Supp_fig_36_BatchMDS_Lung_excluded.pdf")
ggsave(out_pdf, fig36, width = 13.5, height = 12.5, device = cairo_pdf)
message("Wrote ", out_pdf)

message("LUNG_SF36_COMPLETE")
