#!/usr/bin/env Rscript
# Build 22 unnumbered internal diagnostic UCell boxplots across 6 datasets
# strictly under plots/internal_diagnostics/:
#   - 10 new IFN UCell grouped boxplots (5 datasets x {LR, HR}; Stephenson_bench
#     already exists as Stephenson_IFN_UCell_boxplot_author_{LR,HR}.pdf)
#   - 12 new Proliferation UCell grouped boxplots (Option A: two stacked facets
#     G1S on top, G2M on bottom; 6 datasets x {LR, HR})

if (basename(getwd()) == "notebooks") setwd("..")
root <- normalizePath(".")
Sys.setenv(PROJECT_ROOT = root)

suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(jsonlite)
})

out_dir <- file.path(root, "plots/internal_diagnostics")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
data_dir <- file.path(root, "data/derived/ucell_internal_diagnostics_20261207")

# ------------------------------------------------------------------------------
# Helper: Load Stephenson_bench (canonical 53 samples) from local cells.feather
# ------------------------------------------------------------------------------
load_stephenson_bench <- function() {
  cells_path <- file.path(root, "data/derived/stephenson_ucell_cells_20261026/cells.feather")
  rel <- readRDS(file.path(root, "data/derived/access_v2/analysis_release.rds"))
  row_lr <- rel$ledger[
    rel$ledger$dataset == "Stephenson" &
      rel$ledger$view == "benchmark_analysis" &
      rel$ledger$method_key == "ECODA_authors_LR",
  ][1, ]
  bundle_lr <- readRDS(row_lr$artifact_path)[[row_lr$bundle_key]]
  ids53 <- sort(names(bundle_lr$labels))

  cols <- c("Sample", "Status", "initial_clustering", "full_clustering",
            "IFN_UCell", "cellCycle.G1S_UCell", "cellCycle.G2M_UCell")
  df <- as.data.frame(arrow::read_feather(cells_path, col_select = tidyselect::all_of(cols)))
  for (c in cols[1:4]) df[[c]] <- as.character(df[[c]])
  df <- df[df$Sample %in% ids53, , drop = FALSE]
  stopifnot(nrow(df) == 415482L, length(unique(df$Sample)) == 53L)

  agg <- function(ct_col) {
    df %>%
      dplyr::group_by(Sample, Label = Status, cell_type = .data[[ct_col]]) %>%
      dplyr::summarise(
        n_cells = dplyr::n(),
        mean_IFN = mean(IFN_UCell),
        mean_G1S = mean(cellCycle.G1S_UCell),
        mean_G2M = mean(cellCycle.G2M_UCell),
        .groups = "drop"
      )
  }
  list(
    LR = agg("initial_clustering"),
    HR = agg("full_clustering"),
    n_cells = nrow(df),
    n_samples = length(unique(df$Sample))
  )
}

# ------------------------------------------------------------------------------
# Helper: Choose clean label ordering and palette per dataset
# ------------------------------------------------------------------------------
get_label_config <- function(labels_vec) {
  lvls <- sort(unique(as.character(labels_vec)))
  # Put Healthy / control / Normal first
  is_ctrl <- grepl("^(healthy|control|normal|hc|ctrl|ref|reference)$", lvls, ignore.case = TRUE)
  ctrl <- lvls[is_ctrl]
  non_ctrl <- lvls[!is_ctrl]

  # Order known multi-level severity / disease progressions cleanly
  if (setequal(lvls, c("Healthy", "Noninflamed", "Inflamed"))) {
    ordered <- c("Healthy", "Noninflamed", "Inflamed")
    pal <- c(Healthy = "#00BFC4", Noninflamed = "#E69F00", Inflamed = "#F8766D")
    primary <- "Inflamed"
  } else if (setequal(lvls, c("Healthy", "Covid"))) {
    ordered <- c("Healthy", "Covid")
    pal <- c(Healthy = "#00BFC4", Covid = "#F8766D")
    primary <- "Covid"
  } else if (length(lvls) == 2L && length(ctrl) == 1L) {
    ordered <- c(ctrl, non_ctrl)
    pal <- stats::setNames(c("#00BFC4", "#F8766D"), ordered)
    primary <- non_ctrl[1]
  } else {
    # General multi-group palette with control in teal
    ordered <- c(ctrl, non_ctrl)
    base_cols <- c("#00BFC4", "#E69F00", "#F8766D", "#7CAE00", "#C77CFF", "#0072B2", "#D55E00", "#CC79A7")
    if (length(ctrl) == 0L) {
      pal <- stats::setNames(base_cols[seq_along(ordered)], ordered)
      primary <- NULL
    } else {
      pal <- stats::setNames(c("#00BFC4", base_cols[-1][seq_along(non_ctrl)]), ordered)
      primary <- non_ctrl[length(non_ctrl)]
    }
  }
  list(levels = ordered, palette = pal, primary = primary)
}

compute_plot_width <- function(n_cts, n_groups) {
  if (n_cts <= 5L) return(8.5)
  per_ct <- max(0.36, 0.15 * n_groups + 0.14)
  w <- 2.4 + n_cts * per_ct
  max(10.0, min(36.0, w))
}

compute_x_text_size <- function(n_cts) {
  if (n_cts <= 20L) return(9.5)
  if (n_cts <= 40L) return(8.5)
  if (n_cts <= 60L) return(7.6)
  return(6.8)
}

compute_point_size <- function(n_cts, n_samples) {
  if (n_cts <= 20L && n_samples <= 80L) return(1.4)
  if (n_cts <= 40L && n_samples <= 150L) return(1.05)
  return(0.75)
}

# ------------------------------------------------------------------------------
# Plot builder 1: IFN_UCell grouped boxplot (0.05 & 0.10 dashed lines)
# ------------------------------------------------------------------------------
build_ifn_plot <- function(df, ds_label, res_label, ct_col_label, label_col_name) {
  df <- df %>%
    dplyr::filter(!is.na(cell_type), nzchar(cell_type), cell_type != "nan", cell_type != "NA") %>%
    dplyr::mutate(Label = as.character(Label), cell_type = as.character(cell_type))

  cfg <- get_label_config(df$Label)
  df$Label <- factor(df$Label, levels = cfg$levels)

  # Order cell types by primary disease group mean (or overall max group mean) descending
  if (!is.null(cfg$primary) && any(df$Label == cfg$primary)) {
    ct_ord <- df %>%
      dplyr::filter(Label == cfg$primary) %>%
      dplyr::group_by(cell_type) %>%
      dplyr::summarise(ord_val = mean(mean_IFN, na.rm = TRUE), .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(ord_val)) %>%
      dplyr::pull(cell_type)
  } else {
    ct_ord <- df %>%
      dplyr::group_by(cell_type, Label) %>%
      dplyr::summarise(m = mean(mean_IFN, na.rm = TRUE), .groups = "drop") %>%
      dplyr::group_by(cell_type) %>%
      dplyr::summarise(ord_val = max(m, na.rm = TRUE), .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(ord_val)) %>%
      dplyr::pull(cell_type)
  }
  ct_ord <- c(ct_ord, sort(setdiff(unique(df$cell_type), ct_ord)))
  df$cell_type <- factor(df$cell_type, levels = ct_ord)

  n_cts <- length(ct_ord)
  n_samples <- length(unique(df$Sample))
  n_groups <- length(cfg$levels)
  pt_sz <- compute_point_size(n_cts, n_samples)
  x_sz <- compute_x_text_size(n_cts)
  sample_counts <- df %>%
    dplyr::distinct(Sample, Label) %>%
    dplyr::count(Label)
  grp_txt <- paste(sprintf("%d %s", sample_counts$n, sample_counts$Label), collapse = ", ")

  p <- ggplot2::ggplot(df, ggplot2::aes(x = cell_type, y = mean_IFN, fill = Label, color = Label)) +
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
      linewidth = 0.4
    ) +
    ggplot2::geom_point(
      position = ggplot2::position_jitterdodge(
        jitter.width = 0.16,
        dodge.width = 0.78,
        seed = 20261207L
      ),
      size = pt_sz,
      alpha = 0.75
    ) +
    ggplot2::annotate(
      "text",
      x = n_cts + 0.58,
      y = c(0.05, 0.10),
      label = c("0.05", "0.10"),
      hjust = 0,
      vjust = 0.5,
      size = 3.0,
      fontface = "bold",
      color = c("#555555", "#222222")
    ) +
    ggplot2::scale_fill_manual(values = cfg$palette, breaks = cfg$levels) +
    ggplot2::scale_color_manual(values = cfg$palette, breaks = cfg$levels) +
    ggplot2::scale_y_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0.02, 0.06))) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(
      title = sprintf("%s IFN_UCell by Cell Type: Author %s (%s)", ds_label, res_label, ct_col_label),
      subtitle = sprintf("Per-sample mean IFN_UCell across %d cell types (n = %d samples: %s); dashed lines at 0.05 & 0.10", n_cts, n_samples, grp_txt),
      x = NULL,
      y = "Per-sample mean IFN_UCell",
      fill = label_col_name,
      color = label_col_name
    ) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_line(color = "grey92", linewidth = 0.3),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1, size = x_sz),
      axis.text.y = ggplot2::element_text(size = 9.5),
      plot.title = ggplot2::element_text(face = "bold", size = 12.5),
      plot.subtitle = ggplot2::element_text(size = 9.2, color = "grey25"),
      legend.position = "top",
      legend.justification = "left",
      plot.margin = ggplot2::margin(t = 10, r = 34, b = 10, l = 10)
    )

  list(plot = p, width = compute_plot_width(n_cts, n_groups), height = 6.4, n_cts = n_cts)
}

# ------------------------------------------------------------------------------
# Plot builder 2: Proliferation G1S + G2M stacked facets (Option A)
# ------------------------------------------------------------------------------
build_prolif_plot <- function(df, ds_label, res_label, ct_col_label, label_col_name,
                              include_combined = FALSE) {
  df <- df %>%
    dplyr::filter(!is.na(cell_type), nzchar(cell_type), cell_type != "nan", cell_type != "NA") %>%
    dplyr::mutate(Label = as.character(Label), cell_type = as.character(cell_type))

  cfg <- get_label_config(df$Label)
  df$Label <- factor(df$Label, levels = cfg$levels)

  df$mean_prolif <- 0.5 * (df$mean_G1S + df$mean_G2M)
  if (!is.null(cfg$primary) && any(df$Label == cfg$primary)) {
    ct_ord <- df %>%
      dplyr::filter(Label == cfg$primary) %>%
      dplyr::group_by(cell_type) %>%
      dplyr::summarise(ord_val = mean(mean_prolif, na.rm = TRUE), .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(ord_val)) %>%
      dplyr::pull(cell_type)
  } else {
    ct_ord <- df %>%
      dplyr::group_by(cell_type, Label) %>%
      dplyr::summarise(m = mean(mean_prolif, na.rm = TRUE), .groups = "drop") %>%
      dplyr::group_by(cell_type) %>%
      dplyr::summarise(ord_val = max(m, na.rm = TRUE), .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(ord_val)) %>%
      dplyr::pull(cell_type)
  }
  ct_ord <- c(ct_ord, sort(setdiff(unique(df$cell_type), ct_ord)))

  if (isTRUE(include_combined)) {
    long_df <- df %>%
      dplyr::select(Sample, Label, cell_type, G1S = mean_G1S, G2M = mean_G2M, Combined = mean_prolif) %>%
      tidyr::pivot_longer(cols = c("G1S", "G2M", "Combined"), names_to = "Phase", values_to = "mean_score") %>%
      dplyr::mutate(
        cell_type = factor(cell_type, levels = ct_ord),
        Phase = factor(Phase, levels = c("G1S", "G2M", "Combined"),
                       labels = c("cellCycle.G1S_UCell", "cellCycle.G2M_UCell", "Combined: mean(G1S, G2M)"))
      )
    title_txt <- sprintf("%s Proliferation (G1S, G2M & Combined Mean) UCell by Cell Type: Author %s (%s)", ds_label, res_label, ct_col_label)
    plot_h <- 12.6
  } else {
    long_df <- df %>%
      dplyr::select(Sample, Label, cell_type, G1S = mean_G1S, G2M = mean_G2M) %>%
      tidyr::pivot_longer(cols = c("G1S", "G2M"), names_to = "Phase", values_to = "mean_score") %>%
      dplyr::mutate(
        cell_type = factor(cell_type, levels = ct_ord),
        Phase = factor(Phase, levels = c("G1S", "G2M"),
                       labels = c("cellCycle.G1S_UCell", "cellCycle.G2M_UCell"))
      )
    title_txt <- sprintf("%s Proliferation (G1S & G2M) UCell by Cell Type: Author %s (%s)", ds_label, res_label, ct_col_label)
    plot_h <- 9.2
  }

  n_cts <- length(ct_ord)
  n_samples <- length(unique(df$Sample))
  n_groups <- length(cfg$levels)
  pt_sz <- compute_point_size(n_cts, n_samples)
  x_sz <- compute_x_text_size(n_cts)
  sample_counts <- df %>%
    dplyr::distinct(Sample, Label) %>%
    dplyr::count(Label)
  grp_txt <- paste(sprintf("%d %s", sample_counts$n, sample_counts$Label), collapse = ", ")

  p <- ggplot2::ggplot(long_df, ggplot2::aes(x = cell_type, y = mean_score, fill = Label, color = Label)) +
    ggplot2::geom_boxplot(
      outlier.shape = NA,
      width = 0.68,
      position = ggplot2::position_dodge(width = 0.78),
      alpha = 0.35,
      linewidth = 0.4
    ) +
    ggplot2::geom_point(
      position = ggplot2::position_jitterdodge(
        jitter.width = 0.16,
        dodge.width = 0.78,
        seed = 20261207L
      ),
      size = pt_sz,
      alpha = 0.75
    ) +
    ggplot2::facet_wrap(~ Phase, ncol = 1, scales = "free_y") +
    ggplot2::scale_fill_manual(values = cfg$palette, breaks = cfg$levels) +
    ggplot2::scale_color_manual(values = cfg$palette, breaks = cfg$levels) +
    ggplot2::scale_y_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0.02, 0.06))) +
    ggplot2::labs(
      title = title_txt,
      subtitle = sprintf("Per-sample mean cell-cycle UCell across %d cell types (n = %d samples: %s)", n_cts, n_samples, grp_txt),
      x = NULL,
      y = "Per-sample mean UCell score",
      fill = label_col_name,
      color = label_col_name
    ) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_line(color = "grey92", linewidth = 0.3),
      strip.background = ggplot2::element_rect(fill = "grey95", color = "grey70", linewidth = 0.4),
      strip.text = ggplot2::element_text(face = "bold", size = 10.5),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1, size = x_sz),
      axis.text.y = ggplot2::element_text(size = 9.5),
      plot.title = ggplot2::element_text(face = "bold", size = 12.5),
      plot.subtitle = ggplot2::element_text(size = 9.2, color = "grey25"),
      legend.position = "top",
      legend.justification = "left",
      plot.margin = ggplot2::margin(t = 10, r = 14, b = 10, l = 10)
    )

  list(plot = p, width = compute_plot_width(n_cts, n_groups), height = plot_h, n_cts = n_cts)
}

# ------------------------------------------------------------------------------
# Dataset registry (6 datasets x {LR, HR})
# ------------------------------------------------------------------------------
steph_bench <- load_stephenson_bench()

datasets_spec <- list(
  list(
    prefix = "Stephenson_bench",
    label = "Stephenson (Benchmark)",
    label_col = "Status",
    lr_col = "initial_clustering",
    hr_col = "full_clustering",
    make_ifn = FALSE, # Already exists as Stephenson_IFN_UCell_boxplot_author_{LR,HR}.pdf
    lr_df = steph_bench$LR,
    hr_df = steph_bench$HR
  ),
  list(
    prefix = "Smillie_bench",
    label = "Smillie (Benchmark)",
    label_col = "Condition",
    lr_col = "OriginalAnnotationLevel2",
    hr_col = "OriginalAnnotationLevel3",
    make_ifn = TRUE,
    lr_path = file.path(data_dir, "Smillie_bench_ucell_summary_LR.feather"),
    hr_path = file.path(data_dir, "Smillie_bench_ucell_summary_HR.feather")
  ),
  list(
    prefix = "Covid19_PBMC_batch",
    label = "Covid19_PBMC (Batch Uncorrected)",
    label_col = "CoVID-19 severity",
    lr_col = "majorType",
    hr_col = "celltype",
    make_ifn = TRUE,
    lr_path = file.path(data_dir, "Covid19_PBMC_batch_ucell_summary_LR.feather"),
    hr_path = file.path(data_dir, "Covid19_PBMC_batch_ucell_summary_HR.feather")
  ),
  list(
    prefix = "Kidney_KPMP_full_batch",
    label = "Kidney_KPMP_full (Batch Uncorrected)",
    label_col = "condition.l1",
    lr_col = "subclass.l1",
    hr_col = "subclass.l3",
    make_ifn = TRUE,
    lr_path = file.path(data_dir, "Kidney_KPMP_full_batch_ucell_summary_LR.feather"),
    hr_path = file.path(data_dir, "Kidney_KPMP_full_batch_ucell_summary_HR.feather")
  ),
  list(
    prefix = "Lupus_PBMC_batch",
    label = "Lupus_PBMC (Batch Uncorrected)",
    label_col = "Status",
    lr_col = "ct_cov",
    hr_col = "louvain",
    make_ifn = TRUE,
    lr_path = file.path(data_dir, "Lupus_PBMC_batch_ucell_summary_LR.feather"),
    hr_path = file.path(data_dir, "Lupus_PBMC_batch_ucell_summary_HR.feather")
  ),
  list(
    prefix = "Stephenson_batch",
    label = "Stephenson (Batch Uncorrected)",
    label_col = "Status",
    lr_col = "initial_clustering",
    hr_col = "full_clustering",
    make_ifn = TRUE,
    lr_path = file.path(data_dir, "Stephenson_batch_ucell_summary_LR.feather"),
    hr_path = file.path(data_dir, "Stephenson_batch_ucell_summary_HR.feather")
  )
)

written <- character(0)
for (ds in datasets_spec) {
  for (res in c("LR", "HR")) {
    df <- if (res == "LR") {
      if (!is.null(ds$lr_df)) ds$lr_df else as.data.frame(arrow::read_feather(ds$lr_path))
    } else {
      if (!is.null(ds$hr_df)) ds$hr_df else as.data.frame(arrow::read_feather(ds$hr_path))
    }
    ct_col_label <- if (res == "LR") ds$lr_col else ds$hr_col

    if (isTRUE(ds$make_ifn)) {
      res_ifn <- build_ifn_plot(df, ds$label, res, ct_col_label, ds$label_col)
      out_ifn <- file.path(out_dir, sprintf("%s_IFN_UCell_boxplot_author_%s.pdf", ds$prefix, res))
      ggplot2::ggsave(out_ifn, plot = res_ifn$plot, width = res_ifn$width, height = res_ifn$height, device = "pdf")
      cat(sprintf("Wrote %s (n_cts=%d, %.1fx%.1f in)\n", basename(out_ifn), res_ifn$n_cts, res_ifn$width, res_ifn$height))
      written <- c(written, out_ifn)
    }

    res_pr <- build_prolif_plot(
      df, ds$label, res, ct_col_label, ds$label_col,
      include_combined = (identical(ds$prefix, "Smillie_bench") && identical(res, "HR"))
    )
    out_pr <- file.path(out_dir, sprintf("%s_Proliferation_G1S_G2M_UCell_boxplot_author_%s.pdf", ds$prefix, res))
    ggplot2::ggsave(out_pr, plot = res_pr$plot, width = res_pr$width, height = res_pr$height, device = "pdf")
    cat(sprintf("Wrote %s (n_cts=%d, %.1fx%.1f in)\n", basename(out_pr), res_pr$n_cts, res_pr$width, res_pr$height))
    written <- c(written, out_pr)
  }
}

cat(sprintf("\nTOTAL WRITTEN: %d PDFs under %s\n", length(written), out_dir))
stopifnot(length(written) == 22L)
