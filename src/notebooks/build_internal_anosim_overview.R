#!/usr/bin/env Rscript
# Build internal diagnostic overview of biological ANOSIM across ALL 11 benchmark
# datasets and ALL 8 batch-effect corrected datasets (6 retained + Alzheimer & Lung excluded).
# Output: plots/internal_diagnostics/overview_anosim_benchmark_vs_batch_corrected.pdf
#
# Rules enforced:
#   - Strict majority_only Lupus_PBMC (from batch_6cohort_release_20261126, NEVER p6_20261110_v3)
#   - ECODA_authors CT-drop (|ΔCLR| >= 2) for ALL 8 batch cohorts (NO limma for ECODA)
#   - NO Harmony + CT-drop
#   - Exclude Shuffled_baseline from summary stats (boxplot, mean ± SD, max)
#   - Horizontal dashed threshold line at ANOSIM = 0.15 cleanly separating all 11 benchmark
#     + 6 retained batch cohorts above 0.15 from excluded Alzheimer (0.143) & Lung (0.060) below.

if (basename(getwd()) == "notebooks") setwd("..")
root <- normalizePath(".", mustWork = TRUE)

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(grid)
})

set.seed(42)

# 1. Benchmark (n = 11) — 11 real main methods (excluding Shuffled_baseline)
bench_core <- read.csv(
  "data/derived/benchmark_reporting_20261110_v2/core_scores.csv",
  stringsAsFactors = FALSE
)
bench_method_map <- c(
  ECODA_authors_HR = "ECODA_authors",
  Pseudobulk_hvg2000 = "Pseudobulk",
  MOFA_hvg2000_factors15 = "MOFA",
  scITD_hvg2000_factors5 = "scITD",
  MrVI_hvg2000 = "MrVI",
  scPoli_hvg2000_dims15_highres = "scPoli",
  PILOT_hvg2000 = "PILOT",
  GloScope_hvg2000_pcadims30 = "GloScope",
  GloProp = "GloProp",
  QOT_hvg2000 = "QOT",
  `PILOT-GM-VAE_hvg2000` = "PILOT-GM-VAE"
)
bench_display_map <- c(
  Adams = "Adams",
  Bassez = "Bassez",
  GongSharma = "Gong & Sharma",
  Kfoury = "Kfoury",
  Kim = "Kim",
  Lee = "Lee",
  Pelka = "Pelka",
  Smillie = "Smillie",
  Stephenson = "Stephenson (Ncl)",
  Wu = "Wu",
  Zhang = "Zhang"
)

bench_df <- bench_core %>%
  filter(metric == "anosim_score", method_key %in% names(bench_method_map)) %>%
  transmute(
    facet_group = "Benchmark (n = 11)",
    dataset_raw = dataset,
    dataset = unname(bench_display_map[dataset]),
    status = "Retained",
    method = unname(bench_method_map[method_key]),
    anosim = as.numeric(value)
  )
stopifnot(
  nrow(bench_df) == 11L * 11L,
  !anyNA(bench_df$dataset),
  !anyNA(bench_df$anosim),
  all(is.finite(bench_df$anosim))
)

# 2. Batch-effect corrected (n = 8: 6 retained + Alzheimer & Lung excluded)
#    7 real methods per cohort: ECODA_authors (CT-drop), ECODA_Leiden (Harmony),
#    Pseudobulk, GloScope, MrVI, PILOT, QOT.
batch_display_map <- c(
  Breast_cancer = "Breast cancer",
  Covid19_PBMC = "COVID-19 PBMC",
  Joanito = "Joanito",
  Kidney_KPMP_full = "Kidney (KPMP)",
  Lupus_PBMC = "Lupus PBMC",
  Stephenson = "Stephenson",
  Alzheimer = "Alzheimer (excl.)",
  Lung = "Lung (excl.)"
)

# 2a. Final 6 retained cohorts (incl. strict majority_only Lupus_PBMC & ECODA_authors CT-drop)
batch6_raw <- read.csv(
  "data/derived/batch_6cohort_release_20261126/batch_6cohort_scores_combined.csv",
  stringsAsFactors = FALSE
)
batch6_df <- batch6_raw %>%
  filter(
    metric == "anosim_score",
    state == "corrected",
    row_id != "ECODA_Harmony_Leiden_CLR_sigdiff_ctdrop_2"
  ) %>%
  transmute(
    facet_group = "Batch-effect corrected (n = 8)",
    dataset_raw = dataset,
    dataset = unname(batch_display_map[dataset]),
    status = "Retained",
    method = ifelse(method_label == "ECODA_Leiden", "ECODA_Leiden", method_label),
    anosim = as.numeric(value)
  )
stopifnot(
  nrow(batch6_df) == 6L * 7L,
  !anyNA(batch6_df$dataset),
  !anyNA(batch6_df$anosim)
)

# 2b. Alzheimer (excluded) — 6 non-ECODA-limma methods + ECODA_authors CT-drop
non_auth_map <- c(
  ecoda_unsupervised_harmony = "ECODA_Leiden",
  Pseudobulk_hvg2000 = "Pseudobulk",
  GloScope_hvg2000_pcadims30 = "GloScope",
  MrVI_hvg2000 = "MrVI",
  PILOT_hvg2000 = "PILOT",
  QOT_hvg2000 = "QOT"
)

batch7_cor <- read.csv(
  "data/derived/batch_7cohort_release_20261121/batch_7cohort_scores_corrected.csv",
  stringsAsFactors = FALSE
)
alz_6 <- batch7_cor %>%
  filter(dataset == "Alzheimer", metric == "anosim_score", method_key %in% names(non_auth_map)) %>%
  transmute(
    facet_group = "Batch-effect corrected (n = 8)",
    dataset_raw = "Alzheimer",
    dataset = batch_display_map[["Alzheimer"]],
    status = "Excluded",
    method = unname(non_auth_map[method_key]),
    anosim = as.numeric(value)
  )
becm_tab <- read.csv(
  "data/derived/ECODA_becm_comp_20261121_v2/ANOSIM_scores_and_cell_type_counts.csv",
  stringsAsFactors = FALSE
)
alz_ctdrop_val <- becm_tab %>%
  filter(dataset == "Alzheimer", method_id == "ECODA_authors_sigdiff_ctdrop_2") %>%
  pull(biological_anosim)
stopifnot(length(alz_ctdrop_val) == 1L, is.finite(alz_ctdrop_val))
alz_auth <- data.frame(
  facet_group = "Batch-effect corrected (n = 8)",
  dataset_raw = "Alzheimer",
  dataset = batch_display_map[["Alzheimer"]],
  status = "Excluded",
  method = "ECODA_authors",
  anosim = as.numeric(alz_ctdrop_val),
  stringsAsFactors = FALSE
)
alz_df <- rbind(alz_auth, alz_6)
stopifnot(nrow(alz_df) == 7L)

# 2c. Lung (excluded) — 6 non-ECODA-limma methods + ECODA_authors CT-drop (computed from 80-sample Bamboo RDS)
p6_cor <- read.csv(
  "data/batch_effect/batch_effect_corrected/p6_batch_majority_current_20261110_v3/heatmap_scores.csv",
  stringsAsFactors = FALSE
)
lung_6 <- p6_cor %>%
  filter(dataset == "Lung", metric == "anosim_score", method_key %in% names(non_auth_map)) %>%
  transmute(
    facet_group = "Batch-effect corrected (n = 8)",
    dataset_raw = "Lung",
    dataset = batch_display_map[["Lung"]],
    status = "Excluded",
    method = unname(non_auth_map[method_key]),
    anosim = as.numeric(value)
  )
lung_ctdrop_csv <- read.csv("data/derived/lung_ctdrop_20261204/lung_ctdrop_scores.csv", stringsAsFactors = FALSE)
stopifnot(nrow(lung_ctdrop_csv) == 1L, is.finite(lung_ctdrop_csv$biological_anosim))
lung_auth <- data.frame(
  facet_group = "Batch-effect corrected (n = 8)",
  dataset_raw = "Lung",
  dataset = batch_display_map[["Lung"]],
  status = "Excluded",
  method = "ECODA_authors",
  anosim = as.numeric(lung_ctdrop_csv$biological_anosim),
  stringsAsFactors = FALSE
)
lung_df <- rbind(lung_auth, lung_6)
stopifnot(nrow(lung_df) == 7L)

all_df <- rbind(bench_df, batch6_df, alz_df, lung_df)
all_df$facet_group <- factor(
  all_df$facet_group,
  levels = c("Benchmark (n = 11)", "Batch-effect corrected (n = 8)")
)
all_df$status <- factor(all_df$status, levels = c("Retained", "Excluded"))

# Summary stats per (facet_group, dataset): mean, SD, max, best method
summary_df <- all_df %>%
  group_by(facet_group, dataset_raw, dataset, status) %>%
  summarise(
    n_methods = n(),
    mean_anosim = mean(anosim),
    sd_anosim = sd(anosim),
    max_anosim = max(anosim),
    best_method = method[which.max(anosim)],
    .groups = "drop"
  ) %>%
  arrange(facet_group, desc(max_anosim))

cat("\n=== Per-Dataset Biological ANOSIM Summary ===\n")
print(as.data.frame(summary_df), row.names = FALSE, digits = 4)

# Verify clean separation by ANOSIM = 0.15
stopifnot(
  all(summary_df$max_anosim[summary_df$status == "Retained"] > 0.15),
  all(summary_df$max_anosim[summary_df$status == "Excluded"] < 0.15)
)

# Order datasets within each facet by descending max ANOSIM
dataset_order <- summary_df$dataset
all_df$dataset <- factor(all_df$dataset, levels = dataset_order)
summary_df$dataset <- factor(summary_df$dataset, levels = dataset_order)

max_pts <- summary_df %>%
  mutate(max_label = sprintf("%.3f", max_anosim))

fill_pal <- c(Retained = "#DCEAF7", Excluded = "#FADBD8")
border_pal <- c(Retained = "#2B5C8F", Excluded = "#B2182B")

p_overview <- ggplot(all_df, aes(x = dataset, y = anosim)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.4) +
  geom_hline(yintercept = 0.15, linetype = "dashed", colour = "#B2182B", linewidth = 0.7) +
  geom_boxplot(
    aes(fill = status, colour = status),
    width = 0.56, outlier.shape = NA, alpha = 0.85, linewidth = 0.5
  ) +
  geom_jitter(
    width = 0.14, height = 0, size = 1.9, alpha = 0.65, colour = "grey30"
  ) +
  geom_errorbar(
    data = summary_df,
    aes(x = dataset, ymin = mean_anosim - sd_anosim, ymax = mean_anosim + sd_anosim),
    inherit.aes = FALSE,
    width = 0.22, linewidth = 0.55, colour = "grey10"
  ) +
  geom_point(
    data = summary_df,
    aes(x = dataset, y = mean_anosim),
    inherit.aes = FALSE,
    shape = 16, size = 2.4, colour = "grey10"
  ) +
  geom_point(
    data = max_pts,
    aes(x = dataset, y = max_anosim, colour = status),
    inherit.aes = FALSE,
    shape = 18, size = 3.8
  ) +
  geom_text(
    data = max_pts,
    aes(x = dataset, y = max_anosim + 0.035, label = max_label, colour = status),
    inherit.aes = FALSE,
    size = 3.0, fontface = "bold"
  ) +
  facet_grid(~facet_group, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = fill_pal, name = "Cohort status") +
  scale_colour_manual(values = border_pal, name = "Cohort status") +
  coord_cartesian(ylim = c(-0.12, 0.98)) +
  scale_y_continuous(breaks = seq(-0.1, 0.9, by = 0.1)) +
  labs(
    title = "Biological ANOSIM Across All Benchmark (n = 11) and Multi-Batch Corrected (n = 8) Cohorts",
    subtitle = "Boxes: IQR across real methods (excl. Shuffled_baseline); black dot ± bar: mean ± SD; diamond: max ANOSIM; red dashed line: inclusion threshold (0.15)",
    x = NULL,
    y = "Biological ANOSIM (R)"
  ) +
  theme_bw(base_size = 11.5) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    strip.background = element_rect(fill = "#ECEFF3", colour = "grey65"),
    strip.text = element_text(size = 11.5, face = "bold", margin = margin(t = 5, b = 5)),
    plot.title = element_text(size = 13.5, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 9.8, colour = "grey30", hjust = 0.5, margin = margin(b = 8)),
    axis.text.x = element_text(angle = 38, hjust = 1, size = 10, colour = "grey15"),
    axis.text.y = element_text(size = 10),
    axis.title.y = element_text(size = 11.5, face = "bold"),
    legend.position = "bottom",
    legend.title = element_text(size = 10.5, face = "bold"),
    legend.text = element_text(size = 10),
    plot.margin = margin(10, 12, 8, 10)
  )

out_dir <- file.path("plots", "internal_diagnostics")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_pdf <- file.path(out_dir, "overview_anosim_benchmark_vs_batch_corrected.pdf")
ggsave(out_pdf, p_overview, width = 14.5, height = 6.8, device = cairo_pdf)
message("Wrote ", out_pdf)

message("INTERNAL_ANOSIM_OVERVIEW_COMPLETE")
