#!/usr/bin/env Rscript
# Evaluate splitting Cycling T, Cycling Monocytes, and Cycling B in Smillie
# (benchmark_analysis, 64 samples, 197,706 cells) by G1S, G2M, mean(G1S, G2M),
# and max(G1S, G2M) UCell scores, and compare against all 14 canonical Figure 2A
# benchmark methods on Smillie (raw metrics + min-max-scaled separation score).

if (basename(getwd()) == "notebooks") setwd("..")
root <- normalizePath(".")
Sys.setenv(PROJECT_ROOT = root)

suppressPackageStartupMessages({
  source("src/utils/load_all_functions.R")
  source("src/utils/evaluation_scores.R")
  library(arrow)
  library(dplyr)
})

out_dir <- file.path(root, "data/derived/smillie_prolif_split_20261208")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Load cell-level obs feather & verify algebraic equivalence of combined mean
# ------------------------------------------------------------------------------
obs_path <- file.path(out_dir, "smillie_obs_prolif.feather")
stopifnot(file.exists(obs_path))
cells <- as.data.frame(arrow::read_feather(obs_path))
for (col in c("Sample", "Condition", "OriginalAnnotationLevel2", "OriginalAnnotationLevel3")) {
  cells[[col]] <- as.character(cells[[col]])
}
stopifnot(
  nrow(cells) == 197706L,
  length(unique(cells$Sample)) == 64L,
  !anyNA(cells$cellCycle.G1S_UCell),
  !anyNA(cells$cellCycle.G2M_UCell)
)

cells$prolif_mean <- 0.5 * (cells$cellCycle.G1S_UCell + cells$cellCycle.G2M_UCell)
cells$prolif_max  <- pmax(cells$cellCycle.G1S_UCell, cells$cellCycle.G2M_UCell)

# Verify per-cell mean -> group mean == 0.5 * (group mean G1S + group mean G2M)
agg_check <- cells %>%
  dplyr::group_by(Sample, OriginalAnnotationLevel3) %>%
  dplyr::summarise(
    m_g1s = mean(cellCycle.G1S_UCell),
    m_g2m = mean(cellCycle.G2M_UCell),
    m_cell_mean = mean(prolif_mean),
    .groups = "drop"
  ) %>%
  dplyr::mutate(diff = abs(m_cell_mean - 0.5 * (m_g1s + m_g2m)))
max_equiv_diff <- max(agg_check$diff)
cat(sprintf("Algebraic equivalence check max(|mean((G1S+G2M)/2) - (mean(G1S)+mean(G2M))/2|): %.3e\n", max_equiv_diff))
stopifnot(max_equiv_diff < 1e-14)

# ------------------------------------------------------------------------------
# 2. Load canonical access_v2 Smillie bundles & verify baseline ECODA_HR / LR
# ------------------------------------------------------------------------------
rel <- readRDS(file.path(root, "data/derived/access_v2/analysis_release.rds"))
sm_ledger <- rel$ledger[
  rel$ledger$dataset == "Smillie" & rel$ledger$view == "benchmark_analysis", ,
  drop = FALSE
]

load_smillie_bundle <- function(mk) {
  row <- sm_ledger[sm_ledger$method_key == mk, , drop = FALSE]
  stopifnot(nrow(row) == 1L)
  readRDS(row$artifact_path)[[row$bundle_key]]
}

bundle_hr <- load_smillie_bundle("ECODA_authors_HR")
bundle_lr <- load_smillie_bundle("ECODA_authors_LR")
ids64 <- sort(names(bundle_hr$labels))
stopifnot(length(ids64) == 64L, setequal(ids64, unique(cells$Sample)))

sample_meta <- unique(cells[, c("Sample", "Condition")])
sample_meta <- sample_meta[match(ids64, sample_meta$Sample), , drop = FALSE]
stopifnot(
  identical(sample_meta$Sample, ids64),
  identical(as.character(sample_meta$Condition), as.character(bundle_hr$labels[ids64]))
)
labels64 <- stats::setNames(as.character(sample_meta$Condition), ids64)

compute_ecoda_dist <- function(sample_vec, ct_vec, sample_ids) {
  tab <- table(factor(sample_vec, levels = sample_ids), ct_vec)
  raw <- as.matrix(unclass(tab))
  raw <- raw[, colSums(raw) > 0, drop = FALSE]
  clr_mat <- as.matrix(clr(impute_zeros(
    as.data.frame(raw, check.names = FALSE),
    clr_zero_impute_method = "counts_all",
    clr_zero_impute_num = 0.5
  )))
  rownames(clr_mat) <- sample_ids
  list(feat_mat = clr_mat, dist_mat = stats::dist(clr_mat, method = "euclidean"), n_feat = ncol(clr_mat))
}

# Verify exact equivalence against access_v2 ECODA_authors_HR and ECODA_authors_LR
base_hr <- compute_ecoda_dist(cells$Sample, cells$OriginalAnnotationLevel3, ids64)
ref_hr <- as.matrix(bundle_hr$feat_mat[ids64, colnames(base_hr$feat_mat), drop = FALSE])
hr_diff <- max(abs(base_hr$feat_mat - ref_hr))
cat(sprintf("Baseline ECODA_authors_HR max(|recomputed - access_v2|): %.3e (n_feat=%d)\n", hr_diff, base_hr$n_feat))
stopifnot(hr_diff < 1e-10)

base_lr <- compute_ecoda_dist(cells$Sample, cells$OriginalAnnotationLevel2, ids64)
ref_lr <- as.matrix(bundle_lr$feat_mat[ids64, colnames(base_lr$feat_mat), drop = FALSE])
lr_diff <- max(abs(base_lr$feat_mat - ref_lr))
cat(sprintf("Baseline ECODA_authors_LR max(|recomputed - access_v2|): %.3e (n_feat=%d)\n", lr_diff, base_lr$n_feat))
stopifnot(lr_diff < 1e-10)

# ------------------------------------------------------------------------------
# 3. Extract canonical 5-metric scores for all 14 Figure 2A main benchmark methods
# ------------------------------------------------------------------------------
main_methods <- c(
  "ECODA_authors_HR",
  "ECODA_authors_HR_NULL",
  "ECODA_HiTME_HR_layer2",
  "ECODA_seuratres_2",
  "Freq_highres",
  "Pseudobulk_hvg2000",
  "MOFA_hvg2000_factors15",
  "scITD_hvg2000_factors5",
  "MrVI_hvg2000",
  "scPoli_hvg2000_dims15_highres",
  "PILOT_hvg2000",
  "GloScope_hvg2000_pcadims30",
  "QOT_hvg2000",
  "PILOT-GM-VAE_hvg2000"
)
display_map <- c(
  ECODA_authors_HR = "ECODA_authors",
  ECODA_authors_HR_NULL = "Shuffled_baseline",
  ECODA_HiTME_HR_layer2 = "ECODA_automated",
  ECODA_seuratres_2 = "ECODA_Leiden",
  Freq_highres = "ECODA_Freq%",
  Pseudobulk_hvg2000 = "Pseudobulk",
  MOFA_hvg2000_factors15 = "MOFA",
  scITD_hvg2000_factors5 = "scITD",
  MrVI_hvg2000 = "MrVI",
  scPoli_hvg2000_dims15_highres = "scPoli",
  PILOT_hvg2000 = "PILOT",
  GloScope_hvg2000_pcadims30 = "GloScope",
  QOT_hvg2000 = "QOT",
  "PILOT-GM-VAE_hvg2000" = "PILOT-GM-VAE"
)
metrics5 <- evaluation_metrics() # anosim_score, mod_knn3_score, cluster_score, sil_score, lisi_score

score_distance_5 <- function(dist_mat, labels, seed = 20261204L) {
  set.seed(seed)
  sc <- calc_sep_score(dist_mat, labels, parallel = 1L)
  vapply(metrics5, function(m) unname(as.numeric(sc[[m]])), numeric(1))
}

# Collect stored/compatible canonical scores from access_v2 bundles
bench_rows <- lapply(main_methods, function(mk) {
  b <- load_smillie_bundle(mk)
  dmat <- as.matrix(b$dist_mat)
  ids_m <- rownames(dmat)
  labs_m <- if (mk == "ECODA_authors_HR_NULL") b$labels[ids_m] else labels64[ids_m]
  vals <- rep(NA_real_, length(metrics5))
  names(vals) <- metrics5
  if (!is.null(b$scores)) {
    for (m in metrics5) {
      v <- b$scores[[m]]
      if (is.numeric(v) && length(v) == 1L && is.finite(v)) vals[m] <- v
    }
  }
  if (anyNA(vals)) {
    re <- score_distance_5(stats::as.dist(dmat), labs_m)
    vals[is.na(vals)] <- re[is.na(vals)]
  }
  data.frame(
    method_key = mk,
    method = unname(display_map[mk]),
    anosim_score = vals["anosim_score"],
    mod_knn3_score = vals["mod_knn3_score"],
    cluster_score = vals["cluster_score"],
    sil_score = vals["sil_score"],
    lisi_score = vals["lisi_score"],
    raw_mean = mean(vals),
    stringsAsFactors = FALSE
  )
})
bench_df <- do.call(rbind, bench_rows)

# Compute canonical Smillie min-max scaled scores across the 14 main methods
minmax_bounds <- lapply(metrics5, function(m) range(bench_df[[m]]))
names(minmax_bounds) <- metrics5

scale_against_bounds <- function(vals_named, bounds) {
  sc <- vapply(metrics5, function(m) {
    r <- bounds[[m]]
    if (r[1] == r[2]) 0.5 else (vals_named[[m]] - r[1]) / diff(r)
  }, numeric(1))
  mean(sc)
}

bench_df$minmax_mean <- vapply(seq_len(nrow(bench_df)), function(i) {
  v <- as.list(bench_df[i, metrics5])
  scale_against_bounds(v, minmax_bounds)
}, numeric(1))
bench_df <- bench_df[order(-bench_df$minmax_mean), , drop = FALSE]
bench_df$rank <- seq_len(nrow(bench_df))

# Also score base_hr and base_lr directly with score_distance_5 to confirm exact match
sc_hr_base <- score_distance_5(base_hr$dist_mat, labels64)
sc_lr_base <- score_distance_5(base_lr$dist_mat, labels64)
hr_stored <- as.numeric(bench_df[bench_df$method_key == "ECODA_authors_HR", metrics5])
cat("\nCanonical Smillie ECODA_authors_HR stored vs recomputed max diff:",
    max(abs(sc_hr_base - hr_stored)), "\n")

# Helper: compute min-max score both (a) replacing ECODA_authors_HR in the 14-method pool
# and (b) against fixed canonical 14-method bounds
eval_in_benchmark <- function(vals_named, label_name) {
  # (a) Replacing ECODA_authors_HR in 14-method pool
  df_rep <- bench_df[, c("method_key", "method", metrics5)]
  idx <- which(df_rep$method_key == "ECODA_authors_HR")
  for (m in metrics5) df_rep[[m]][idx] <- vals_named[[m]]
  b_rep <- lapply(metrics5, function(m) range(df_rep[[m]]))
  names(b_rep) <- metrics5
  mm_rep <- vapply(seq_len(nrow(df_rep)), function(i) scale_against_bounds(as.list(df_rep[i, metrics5]), b_rep), numeric(1))
  rk_rep <- rank(-mm_rep, ties.method = "min")[idx]
  sc_rep <- mm_rep[idx]

  # (b) Appended to fixed 14-method pool (re-scaled across 15 methods)
  df_app <- rbind(
    bench_df[, c("method_key", "method", metrics5)],
    data.frame(
      method_key = label_name, method = label_name,
      anosim_score = vals_named[["anosim_score"]],
      mod_knn3_score = vals_named[["mod_knn3_score"]],
      cluster_score = vals_named[["cluster_score"]],
      sil_score = vals_named[["sil_score"]],
      lisi_score = vals_named[["lisi_score"]],
      stringsAsFactors = FALSE
    )
  )
  b_app <- lapply(metrics5, function(m) range(df_app[[m]]))
  names(b_app) <- metrics5
  mm_app <- vapply(seq_len(nrow(df_app)), function(i) scale_against_bounds(as.list(df_app[i, metrics5]), b_app), numeric(1))
  idx_app <- nrow(df_app)
  rk_app <- rank(-mm_app, ties.method = "min")[idx_app]
  sc_app <- mm_app[idx_app]

  # (c) Scored against fixed 14-method bounds (no bound shift)
  sc_fixed <- scale_against_bounds(vals_named, minmax_bounds)

  list(
    mm_replace14 = sc_rep, rank_replace14 = rk_rep,
    mm_append15 = sc_app, rank_append15 = rk_app,
    mm_fixed_bounds = sc_fixed
  )
}

# ------------------------------------------------------------------------------
# 4. Evaluate splitting Cycling T, Cycling Monocytes, Cycling B in ECODA_HR
# ------------------------------------------------------------------------------
cycling_cts <- c("Cycling T", "Cycling Monocytes", "Cycling B")
score_cols <- list(
  G1S  = "cellCycle.G1S_UCell",
  G2M  = "cellCycle.G2M_UCell",
  mean = "prolif_mean",
  max  = "prolif_max"
)
thresholds <- list(
  "0.05"   = 0.05,
  "0.10"   = 0.10,
  "0.15"   = 0.15,
  "median" = NA_real_
)

hr_base_mm <- bench_df$minmax_mean[bench_df$method_key == "ECODA_authors_HR"]
hr_base_rk <- bench_df$rank[bench_df$method_key == "ECODA_authors_HR"]
hr_base_raw <- mean(sc_hr_base)

hr_results <- list()
hr_results[[1]] <- data.frame(
  variant = "ECODA_HR_baseline",
  score_type = "none",
  threshold = "none",
  n_feat = base_hr$n_feat,
  anosim_score = sc_hr_base["anosim_score"],
  mod_knn3_score = sc_hr_base["mod_knn3_score"],
  cluster_score = sc_hr_base["cluster_score"],
  sil_score = sc_hr_base["sil_score"],
  lisi_score = sc_hr_base["lisi_score"],
  raw_mean = hr_base_raw,
  delta_raw_mean = 0.0,
  mm_replace14 = hr_base_mm,
  delta_mm_replace14 = 0.0,
  rank_replace14 = hr_base_rk,
  mm_fixed_bounds = hr_base_mm,
  delta_mm_fixed = 0.0,
  stringsAsFactors = FALSE
)

for (st in names(score_cols)) {
  col_nm <- score_cols[[st]]
  vals_vec <- cells[[col_nm]]
  for (th_nm in names(thresholds)) {
    th_val <- thresholds[[th_nm]]
    ct_new <- cells$OriginalAnnotationLevel3
    for (ct in cycling_cts) {
      idx <- which(ct_new == ct)
      cut_v <- if (is.na(th_val)) stats::median(vals_vec[idx]) else th_val
      ct_new[idx] <- ifelse(vals_vec[idx] > cut_v, paste0(ct, "_high"), paste0(ct, "_low"))
    }
    ec <- compute_ecoda_dist(cells$Sample, ct_new, ids64)
    sc <- score_distance_5(ec$dist_mat, labels64)
    ev <- eval_in_benchmark(sc, paste0("ECODA_HR_", st, "_", th_nm))
    hr_results[[length(hr_results) + 1L]] <- data.frame(
      variant = paste0("ECODA_HR_", st, "_t", th_nm),
      score_type = st,
      threshold = th_nm,
      n_feat = ec$n_feat,
      anosim_score = sc["anosim_score"],
      mod_knn3_score = sc["mod_knn3_score"],
      cluster_score = sc["cluster_score"],
      sil_score = sc["sil_score"],
      lisi_score = sc["lisi_score"],
      raw_mean = mean(sc),
      delta_raw_mean = mean(sc) - hr_base_raw,
      mm_replace14 = ev$mm_replace14,
      delta_mm_replace14 = ev$mm_replace14 - hr_base_mm,
      rank_replace14 = ev$rank_replace14,
      mm_fixed_bounds = ev$mm_fixed_bounds,
      delta_mm_fixed = ev$mm_fixed_bounds - hr_base_mm,
      stringsAsFactors = FALSE
    )
  }
}
hr_df <- do.call(rbind, hr_results)
rownames(hr_df) <- NULL

# ------------------------------------------------------------------------------
# 5. Also evaluate ECODA_LR_prolif (splitting all 3 LR cell types) for completeness
# ------------------------------------------------------------------------------
lr_base_ev <- eval_in_benchmark(sc_lr_base, "ECODA_LR_baseline")
lr_base_raw <- mean(sc_lr_base)
lr_results <- list()
lr_results[[1]] <- data.frame(
  variant = "ECODA_LR_baseline",
  score_type = "none",
  threshold = "none",
  n_feat = base_lr$n_feat,
  anosim_score = sc_lr_base["anosim_score"],
  mod_knn3_score = sc_lr_base["mod_knn3_score"],
  cluster_score = sc_lr_base["cluster_score"],
  sil_score = sc_lr_base["sil_score"],
  lisi_score = sc_lr_base["lisi_score"],
  raw_mean = lr_base_raw,
  delta_vs_lr_raw = 0.0,
  mm_append15 = lr_base_ev$mm_append15,
  rank_append15 = lr_base_ev$rank_append15,
  mm_fixed_bounds = lr_base_ev$mm_fixed_bounds,
  stringsAsFactors = FALSE
)

for (st in names(score_cols)) {
  col_nm <- score_cols[[st]]
  vals_vec <- cells[[col_nm]]
  for (th_nm in c("0.05", "0.10")) {
    th_val <- as.numeric(th_nm)
    ct_new <- ifelse(
      vals_vec > th_val,
      paste0(cells$OriginalAnnotationLevel2, "_prolif"),
      paste0(cells$OriginalAnnotationLevel2, "_resting")
    )
    ec <- compute_ecoda_dist(cells$Sample, ct_new, ids64)
    sc <- score_distance_5(ec$dist_mat, labels64)
    ev <- eval_in_benchmark(sc, paste0("ECODA_LR_", st, "_", th_nm))
    lr_results[[length(lr_results) + 1L]] <- data.frame(
      variant = paste0("ECODA_LR_", st, "_t", th_nm),
      score_type = st,
      threshold = th_nm,
      n_feat = ec$n_feat,
      anosim_score = sc["anosim_score"],
      mod_knn3_score = sc["mod_knn3_score"],
      cluster_score = sc["cluster_score"],
      sil_score = sc["sil_score"],
      lisi_score = sc["lisi_score"],
      raw_mean = mean(sc),
      delta_vs_lr_raw = mean(sc) - lr_base_raw,
      mm_append15 = ev$mm_append15,
      rank_append15 = ev$rank_append15,
      mm_fixed_bounds = ev$mm_fixed_bounds,
      stringsAsFactors = FALSE
    )
  }
}
lr_df <- do.call(rbind, lr_results)
rownames(lr_df) <- NULL

# Write CSVs
write.csv(bench_df, file.path(out_dir, "smillie_benchmark_ranking.csv"), row.names = FALSE)
write.csv(hr_df, file.path(out_dir, "smillie_prolif_hr_split_metrics.csv"), row.names = FALSE)
write.csv(lr_df, file.path(out_dir, "smillie_prolif_lr_split_metrics.csv"), row.names = FALSE)

cat("\n=== CANONICAL SMILLIE BENCHMARK RANKING (14 Figure 2A Methods) ===\n")
print(bench_df[, c("rank", "method", "anosim_score", "mod_knn3_score", "cluster_score", "sil_score", "lisi_score", "raw_mean", "minmax_mean")], row.names = FALSE, digits = 4)

cat("\n=== ECODA_HR CYCLING-CT SPLIT RESULTS (Cycling T, Cycling Monocytes, Cycling B) ===\n")
print(hr_df, row.names = FALSE, digits = 4)

cat("\n=== ECODA_LR PROLIF SPLIT RESULTS (B_cells, Myeloid_cells, T_cells) ===\n")
print(lr_df, row.names = FALSE, digits = 4)
