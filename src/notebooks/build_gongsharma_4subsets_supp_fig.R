#!/usr/bin/env Rscript
# Build Supplementary Figure 37: Unscaled benchmark metrics across all 4
# Gong & Sharma (Sound Life) age/sex CMV subsets:
#   - Young males (n=180)  [reused from reviewed core_scores.csv]
#   - Old males (n=196)
#   - Young females (n=238)
#   - Old females (n=254)
#
# Modeled directly on plots/Supp_fig_19_benchmark_unscaled_metrics_perdataset.pdf
# (notebooks/benchmark_analysis.rmd:311-433), omitting paired Wilcoxon
# stat_compare_means because n = 4 strata is underpowered for paired tests.

suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
  library(forcats)
  library(ggplot2)
  library(patchwork)
  library(vegan)
  library(cluster)
  library(igraph)
  library(mclust)
  library(Matrix)
  library(thisutils)
})

source("src/utils/constants.R")
source("src/utils/scoring_metrics.R")
source("src/utils/evaluation_scores.R")

base_dir <- "data/derived/gongsharma_4subsets_20261208"
core_scores_path <- "data/derived/benchmark_reporting_20261110_v2/core_scores.csv"
out_csv <- file.path(base_dir, "gongsharma_4subsets_scores.csv")
out_pdf <- "plots/Supp_fig_37_Gongsharma_4subsets_unscaled_metrics.pdf"
out_png <- "plots/internal_diagnostics/docx_media/Supp_fig_37_Gongsharma_4subsets_unscaled_metrics.png"

dir.create(dirname(out_pdf), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)

verify_md5_sidecar <- function(path) {
  md5_path <- paste0(path, ".md5")
  if (!file.exists(path)) stop("Missing artifact: ", path)
  if (!file.exists(md5_path)) stop("Missing MD5 sidecar: ", md5_path)
  raw <- paste(readLines(md5_path, warn = FALSE), collapse = " ")
  m <- regexpr("[0-9a-fA-F]{32}", raw)
  if (m < 0L) stop("Unparseable MD5 sidecar: ", md5_path)
  expected <- tolower(regmatches(raw, m))
  actual <- tolower(unname(tools::md5sum(path)))
  if (!identical(actual, expected)) {
    stop(sprintf("MD5 mismatch for %s: expected=%s actual=%s", path, expected, actual))
  }
  invisible(actual)
}

read_rds_verified <- function(path) {
  verify_md5_sidecar(path)
  readRDS(path)
}

read_feather_verified <- function(path) {
  verify_md5_sidecar(path)
  as.data.frame(arrow::read_feather(path), stringsAsFactors = FALSE)
}

extract_distance_from_feather <- function(df, is_embedding = FALSE) {
  idx_col <- "__index_level_0__"
  if (!idx_col %in% colnames(df)) {
    stop("Feather artifact missing ", idx_col)
  }
  ids <- as.character(df[[idx_col]])
  if (anyNA(ids) || anyDuplicated(ids)) {
    stop("Feather artifact has missing or duplicate sample IDs")
  }
  mat <- as.matrix(df[, setdiff(colnames(df), idx_col), drop = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- ids
  if (is_embedding) {
    if (any(!is.finite(mat))) stop("Embedding matrix contains non-finite values")
    return(stats::dist(mat, method = "euclidean"))
  }
  if (!identical(rownames(mat), colnames(mat))) {
    if (!setequal(rownames(mat), colnames(mat))) {
      stop("Distance feather rownames/colnames mismatch")
    }
    mat <- mat[ids, ids, drop = FALSE]
  }
  # Symmetrize tiny float noise (< 1e-10) after verifying symmetry
  if (!isTRUE(all.equal(unname(mat), unname(t(mat)), tolerance = 1e-10))) {
    stop("Distance feather matrix is not symmetric within tolerance 1e-10")
  }
  mat <- 0.5 * (mat + t(mat))
  diag(mat) <- 0
  evaluation_distance(mat)
}

metrics <- evaluation_metrics()
stopifnot(identical(
  metrics,
  c("anosim_score", "mod_knn3_score", "cluster_score", "sil_score", "lisi_score")
))

# ------------------------------------------------------------------
# 1. Reuse reviewed Young males (n=180) scores from core_scores.csv
# ------------------------------------------------------------------
core_df <- read.csv(core_scores_path, stringsAsFactors = FALSE)
ym_df <- core_df %>%
  filter(
    dataset == "GongSharma",
    view == "benchmark_analysis",
    evaluation_id == "primary",
    method_key %in% benchmark_main_method_keys,
    metric %in% metrics
  ) %>%
  transmute(
    dataset = "Gongsharma_cmv_young_males",
    subset_label = "Young males (n=180)",
    method_key = method_key,
    method = unname(method_label_map_main[method_key]),
    metric = metric,
    value = as.numeric(value),
    n_samples = as.integer(n_samples),
    dropped_samples = "",
    score_source = "core_scores_csv_reused"
  )

stopifnot(nrow(ym_df) == length(benchmark_main_method_keys) * length(metrics))

# ------------------------------------------------------------------
# 2. Score the 3 new Gong & Sharma subsets identically via calc_sep_score()
# ------------------------------------------------------------------
new_subsets <- list(
  list(key = "Gongsharma_cmv_old_males",     label = "Old males (n=196)",     expected_n = 196L),
  list(key = "Gongsharma_cmv_young_females", label = "Young females (n=238)", expected_n = 238L),
  list(key = "Gongsharma_cmv_old_females",   label = "Old females (n=254)",   expected_n = 254L)
)

rds_method_files <- c(
  "ECODA_authors_HR"             = "ECODA_authors_HR.rds",
  "ECODA_authors_HR_NULL"        = "ECODA_authors_HR_NULL.rds",
  "GloProp"                      = "GloProp.rds",
  "Pseudobulk_hvg2000"           = "Pseudobulk_hvg2000.rds",
  "MOFA_hvg2000_factors15"       = "MOFA_hvg2000_factors15.rds",
  "scITD_hvg2000_factors5"       = "scITD_hvg2000_factors5.rds",
  "GloScope_hvg2000_pcadims30"   = "GloScope_hvg2000_pcadims30.rds"
)

feather_method_specs <- list(
  "MrVI_hvg2000"                  = list(suffix = "hvg2000_mrvi_dists.feather",                is_embedding = FALSE),
  "scPoli_hvg2000_dims15_highres" = list(suffix = "hvg2000_highres_scpoli_dims15_embs.feather", is_embedding = TRUE),
  "PILOT_hvg2000"                 = list(suffix = "hvg2000_highres_pilot_dists.feather",      is_embedding = FALSE),
  "QOT_hvg2000"                   = list(suffix = "hvg2000_highres_qot_dists.feather",        is_embedding = FALSE),
  "PILOT-GM-VAE_hvg2000"          = list(suffix = "hvg2000_highres_pilotgm_dists.feather",    is_embedding = FALSE)
)

scored_rows <- list()

for (sub in new_subsets) {
  ds <- sub$key
  meta <- read_rds_verified(file.path(base_dir, "results", paste0(ds, "_metadata.rds")))
  true_labels <- meta$labels
  stopifnot(length(true_labels) == sub$expected_n, !is.null(names(true_labels)))
  cat(sprintf("\n=== Scoring %s (%s, n_cells=%d) ===\n", ds, sub$label, meta$n_cells))

  # 2a. R methods (.rds)
  for (mk in names(rds_method_files)) {
    fpath <- file.path(base_dir, "results", paste0(ds, "_", rds_method_files[[mk]]))
    obj <- read_rds_verified(fpath)
    dist_obj <- evaluation_distance(obj$dist_mat)
    ids <- attr(dist_obj, "Labels")
    is_scitd <- identical(mk, "scITD_hvg2000_factors5")
    is_null <- identical(mk, "ECODA_authors_HR_NULL")

    dropped_ids <- setdiff(names(true_labels), ids)
    if (length(dropped_ids) > 0L && !is_scitd) {
      stop(sprintf("Unexpected dropped samples in %s / %s: %s", ds, mk, paste(dropped_ids, collapse = ",")))
    }
    if (length(dropped_ids) > 0L) {
      cat(sprintf("  [scITD exception] %s dropped %d sample(s): %s\n",
                  ds, length(dropped_ids), paste(dropped_ids, collapse = ", ")))
    }

    aligned_true <- .evaluation_named_labels(true_labels, ids, allow_drops = is_scitd)
    if (is_null) {
      used_labels <- .evaluation_named_labels(obj$labels, ids, allow_drops = FALSE)
      if (!identical(sort(as.character(used_labels)), sort(as.character(aligned_true)))) {
        stop(sprintf("NULL labels category count mismatch in %s", ds))
      }
    } else {
      used_labels <- .evaluation_named_labels(obj$labels, ids, allow_drops = FALSE)
      if (!identical(as.character(used_labels), as.character(aligned_true))) {
        stop(sprintf("Stored labels disagree with metadata labels in %s / %s", ds, mk))
      }
    }

    res <- calc_sep_score(dist_obj, used_labels, parallel = 1)
    # Cross-check against stored scores if present
    if (!is.null(obj$scores)) {
      diffs <- vapply(metrics, function(m) abs(res[[m]] - obj$scores[[m]]), numeric(1))
      if (max(diffs) > 1e-8) {
        cat(sprintf("  [info] %s/%s max |rescore - stored| = %.3e\n", ds, mk, max(diffs)))
      }
    }

    scored_rows[[length(scored_rows) + 1L]] <- data.frame(
      dataset = ds,
      subset_label = sub$label,
      method_key = mk,
      method = unname(method_label_map_main[mk]),
      metric = metrics,
      value = vapply(metrics, function(m) as.numeric(res[[m]]), numeric(1)),
      n_samples = length(ids),
      dropped_samples = paste(dropped_ids, collapse = ";"),
      score_source = "calc_sep_score_rds",
      stringsAsFactors = FALSE
    )
  }

  # 2b. Python methods (.feather)
  for (mk in names(feather_method_specs)) {
    spec <- feather_method_specs[[mk]]
    fpath <- file.path(base_dir, "embeddings", paste0(ds, "_", spec$suffix))
    df_feat <- read_feather_verified(fpath)
    dist_obj <- extract_distance_from_feather(df_feat, is_embedding = spec$is_embedding)
    ids <- attr(dist_obj, "Labels")
    used_labels <- .evaluation_named_labels(true_labels, ids, allow_drops = FALSE)
    res <- calc_sep_score(dist_obj, used_labels, parallel = 1)

    scored_rows[[length(scored_rows) + 1L]] <- data.frame(
      dataset = ds,
      subset_label = sub$label,
      method_key = mk,
      method = unname(method_label_map_main[mk]),
      metric = metrics,
      value = vapply(metrics, function(m) as.numeric(res[[m]]), numeric(1)),
      n_samples = length(ids),
      dropped_samples = "",
      score_source = "calc_sep_score_feather",
      stringsAsFactors = FALSE
    )
  }
}

all_scores <- bind_rows(ym_df, bind_rows(scored_rows))
stopifnot(
  nrow(all_scores) == 4L * length(benchmark_main_method_keys) * length(metrics),
  all(is.finite(all_scores$value)),
  !anyNA(all_scores$method)
)

subset_order <- c(
  "Young males (n=180)",
  "Old males (n=196)",
  "Young females (n=238)",
  "Old females (n=254)"
)
all_scores$subset_label <- factor(all_scores$subset_label, levels = subset_order)

# Save CSV atomically
tmp_csv <- paste0(out_csv, ".tmp")
write.csv(all_scores, tmp_csv, row.names = FALSE)
file.rename(tmp_csv, out_csv)
cat(sprintf("\nSaved 4-subset scores CSV (%d rows) to %s\n", nrow(all_scores), out_csv))

# Print summary table of mean scores across the 4 subsets per metric
cat("\n=== Mean unscaled scores across 4 Gong & Sharma subsets ===\n")
summary_tbl <- all_scores %>%
  group_by(method, metric) %>%
  summarise(mean_val = mean(value), sd_val = sd(value), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = metric, values_from = mean_val) %>%
  arrange(desc(anosim_score))
print(as.data.frame(summary_tbl), digits = 4, row.names = FALSE)

# ------------------------------------------------------------------
# 3. Render 3x2 panel figure modeled on Supp_fig_19 (omitting stat_compare_means)
# ------------------------------------------------------------------
pointsize <- 1.8
subset_colors <- c(
  "Young males (n=180)"   = "#E69F00",
  "Old males (n=196)"     = "#56B4E9",
  "Young females (n=238)" = "#009E73",
  "Old females (n=254)"   = "#CC79A7"
)
subset_shapes <- c(
  "Young males (n=180)"   = 16,
  "Old males (n=196)"     = 17,
  "Young females (n=238)" = 15,
  "Old females (n=254)"   = 18
)
subset_linetypes <- c(
  "Young males (n=180)"   = "solid",
  "Old males (n=196)"     = "dashed",
  "Young females (n=238)" = "dotted",
  "Old females (n=254)"   = "dotdash"
)

make_panel <- function(metric_key, y_label) {
  panel_df <- all_scores %>%
    filter(metric == .env$metric_key) %>%
    arrange(method, subset_label)
  ggplot(panel_df, aes(x = fct_reorder(method, value, .desc = TRUE, .fun = mean), y = value)) +
    stat_summary(fun.data = "mean_se", geom = "errorbar", width = 0.2) +
    stat_summary(fun = mean, geom = "bar", fill = "white", color = "black") +
    geom_point(aes(shape = subset_label, color = subset_label), size = pointsize) +
    geom_line(aes(group = subset_label, linetype = subset_label, color = subset_label), alpha = 1) +
    scale_color_manual(values = subset_colors) +
    scale_shape_manual(values = subset_shapes) +
    scale_linetype_manual(values = subset_linetypes) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.10))) +
    labs(x = "", y = y_label) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 65, vjust = 1, hjust = 1))
}

metric_labels <- c(
  anosim_score   = "Separation score (ANOSIM)",
  mod_knn3_score = "Separation score (Modularity (knn3))",
  cluster_score  = "Separation score (ARI)",
  sil_score      = "Separation score (Silhouette)",
  lisi_score     = "Separation score (sLISI)"
)

metric_plots <- lapply(names(metric_labels), function(m) make_panel(m, metric_labels[[m]]))
names(metric_plots) <- names(metric_labels)

combined_plot <- wrap_plots(
  c(metric_plots, list(patchwork::guide_area())),
  ncol = 3, nrow = 2, guides = "collect"
) &
  labs(color = "Gong & Sharma CMV subset", shape = "Gong & Sharma CMV subset", linetype = "Gong & Sharma CMV subset") &
  guides(
    color = guide_legend(ncol = 1),
    shape = guide_legend(ncol = 1),
    linetype = guide_legend(ncol = 1)
  ) &
  theme(
    axis.text.x = element_text(angle = 65, vjust = 1, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title.y = element_text(size = 11.5),
    legend.text = element_text(size = 11),
    legend.title = element_text(size = 12, face = "bold")
  )

ggsave(out_pdf, plot = combined_plot, width = 14, height = 9, device = cairo_pdf)
ggsave(out_png, plot = combined_plot, width = 14, height = 9, dpi = 300, bg = "white")

cat(sprintf("Saved PDF: %s\nSaved PNG: %s\n", out_pdf, out_png))
