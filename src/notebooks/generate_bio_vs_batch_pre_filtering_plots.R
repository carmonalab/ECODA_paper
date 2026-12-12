#!/usr/bin/env Rscript

# Generate all three pre-filtering bio_vs_batch sample-level heatmap sets
# into dedicated subdirectories under plots/batch_effect_bio_vs_batch_pre_filtering/,
# leaving plots/batch_effect_bio_vs_batch/, data/batch_effect/,
# src/utils/batch_effect_analysis.R, and datasets.json untouched.
#
# Visual contract:
# - Zero cells (n == 0): strictly white (#FFFFFF) with muted dark-grey "0".
# - Retained non-zero cells (n > 0): uniform soft green (#B7E4C7) with dark green text (#1B4332).
# - Excluded non-zero cells (excluded batch row or excluded bio column, n > 0):
#   uniform soft red (#F5B7B1) with dark red text (#6E1115).
# - Top "Group exclusion" strip (when a cohort has excluded biological columns):
#   1-to-1 aligned above the main matrix with light-red (#F8D7DA) cells for excluded bio groups.
# - Right-hand panel: aligned exclusion-criterion columns with light-red (#FADBD8) "X" cells.
# - No color-gradient bars; compact discrete swatch key at bottom.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) == 1L) {
  script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg)))
  setwd(normalizePath(file.path(script_dir, "..", "..")))
}

source("src/utils/batch_effect_analysis.R")

CRITERION_NAMES <- c(
  "<2 bio\ngroups",
  "Min\nn < 2",
  "Imbalance\n(<20%/10%)",
  "No\ncontrols",
  "Design /\nstratified",
  "Cohort\nexcluded"
)

verify_sidecar_md5_size <- function(path) {
  if (!file.exists(path) || file.info(path)$size <= 0L) {
    stop("Missing or empty required input file: ", path)
  }
  fields <- .batch_sidecar_fields(path)
  actual_md5 <- tolower(unname(tools::md5sum(path)))
  actual_size <- as.character(file.info(path)$size)
  if (!identical(tolower(fields$MD5), actual_md5)) {
    stop("MD5 mismatch for ", path, ": expected ", fields$MD5, ", got ", actual_md5)
  }
  if (!identical(fields$SIZE, actual_size)) {
    stop("SIZE mismatch for ", path, ": expected ", fields$SIZE, ", got ", actual_size)
  }
  invisible(fields)
}

evaluate_exclusion_annotations <- function(dataset, batch_name, counts_mat, folder_id) {
  row_names <- rownames(counts_mat)
  col_names <- colnames(counts_mat)

  # Excluded biological columns and concise top-strip reasons
  all_col_reasons <- list(
    Alzheimer = c("Reference" = "Single batch,\n<10%"),
    Joanito = c(
      "Tumor-2" = "<10% in 3' seq",
      "LymphNode" = "Single batch,\n<10%"
    ),
    Lung = c(
      "normal" = "0 in kept batches",
      "chronic obstructive pulmonary disease" = "Single batch"
    ),
    Diabetes = c(
      "endocrine pancreas disorder" = "Single batch",
      "type 1 diabetes mellitus" = "Single batch"
    )
  )
  ds_col_reasons <- all_col_reasons[[dataset]]
  if (is.null(ds_col_reasons)) {
    excluded_col_reasons <- character(0)
  } else {
    excluded_col_reasons <- ds_col_reasons[names(ds_col_reasons) %in% col_names]
  }
  excluded_cols <- stats::setNames(col_names %in% names(excluded_col_reasons), col_names)

  # Columns used when evaluating per-row batch balance rules
  if (dataset == "Lung") {
    eval_cols <- setdiff(col_names, "chronic obstructive pulmonary disease")
  } else {
    eval_cols <- setdiff(col_names, names(excluded_col_reasons))
  }
  if (length(eval_cols) == 0L) {
    eval_cols <- col_names
  }

  # Retained vs excluded batch rows
  excluded_rows <- stats::setNames(rep(FALSE, length(row_names)), row_names)
  if (dataset == "Breast_cancer") {
    if (batch_name == "combined") {
      kept <- c("10x 3' v3 | 12 hour", "10x 3' v3 | 15 minute")
      excluded_rows <- stats::setNames(!(row_names %in% kept), row_names)
    } else if (batch_name == "suspension_dissociation_time") {
      kept <- c("12 hour", "15 minute")
      excluded_rows <- stats::setNames(!(row_names %in% kept), row_names)
    } else if (batch_name == "assay") {
      kept <- c("10x 3' v3")
      excluded_rows <- stats::setNames(!(row_names %in% kept), row_names)
    }
  } else if (dataset == "Covid19_PBMC") {
    kept <- c("d02", "d09", "d13")
    excluded_rows <- stats::setNames(!(row_names %in% kept), row_names)
  } else if (dataset == "Diabetes") {
    excluded_rows[] <- TRUE
  } else if (dataset == "Kidney_KPMP_full") {
    if (batch_name == "region.l1") {
      excluded_rows <- stats::setNames(row_names == "Papilla", row_names)
    }
  } else if (dataset == "Lung") {
    kept <- c(
      "Goveia_Carmeliet_2020",
      "Lambrechts_Thienpont_2018_6149v2",
      "Lambrechts_Thienpont_2018_6653",
      "Leader_Merad_2021_10x_3p_v2_beads_cite",
      "Leader_Merad_2021_10x_3p_v2_digest-deadcell_cite",
      "Leader_Merad_2021_10x_5p_v1_CD2"
    )
    excluded_rows <- stats::setNames(!(row_names %in% kept), row_names)
  } else if (dataset == "Lupus_PBMC") {
    kept <- c(
      "dmx_AbFlare-4",
      "dmx_YS-JY-20_pool3",
      "dmx_YS-JY-20_pool4",
      "dmx_YS-JY-21_pool1",
      "dmx_YS-JY-21_pool2",
      "dmx_YS-JY-22_pool5",
      "dmx_YS-JY-22_pool6"
    )
    excluded_rows <- stats::setNames(!(row_names %in% kept), row_names)
  } else if (dataset == "Stephenson") {
    kept <- c("Cambridge", "Ncl")
    excluded_rows <- stats::setNames(!(row_names %in% kept), row_names)
  } else if (dataset %in% c("Myocardial_infarction", "Parkinson")) {
    excluded_rows[] <- TRUE
  }

  criteria_mat <- matrix(
    FALSE,
    nrow = length(row_names),
    ncol = length(CRITERION_NAMES),
    dimnames = list(row_names, CRITERION_NAMES)
  )

  for (r in row_names) {
    if (!isTRUE(excluded_rows[[r]])) next
    vals <- as.numeric(counts_mat[r, eval_cols, drop = TRUE])
    tot <- sum(vals)
    pos <- vals[vals > 0]
    k <- length(pos)

    hit_lt2_bio <- (k < 2L)
    hit_min_n2 <- (k >= 1L && any(pos < 2))
    thresh <- if (k == 2L) 20 else if (k == 3L) 10 else 0
    hit_imbal <- (k >= 2L && tot > 0 && any(100 * pos / tot < thresh - 1e-9))

    criteria_mat[r, "<2 bio\ngroups"] <- hit_lt2_bio
    criteria_mat[r, "Min\nn < 2"] <- hit_min_n2
    criteria_mat[r, "Imbalance\n(<20%/10%)"] <- hit_imbal

    if (dataset == "Covid19_PBMC") {
      if ("control" %in% col_names && counts_mat[r, "control"] == 0) {
        criteria_mat[r, "No\ncontrols"] <- TRUE
      }
      if (folder_id %in% c("02_unfiltered_ge500_9cohorts", "03_unfiltered_ge500_with_excluded_candidates") &&
          r %in% c("d03", "d15")) {
        criteria_mat[r, "Design /\nstratified"] <- TRUE
      }
    } else if (dataset == "Breast_cancer" && batch_name == "assay" && r == "10x 3' v2") {
      criteria_mat[r, "Design /\nstratified"] <- TRUE
    } else if (dataset == "Kidney_KPMP_full" && batch_name == "region.l1" && r == "Papilla") {
      criteria_mat[r, "Design /\nstratified"] <- TRUE
    }

    if (dataset %in% c("Diabetes", "Myocardial_infarction", "Parkinson")) {
      criteria_mat[r, "Cohort\nexcluded"] <- TRUE
    }
  }

  # Fail-closed invariant: every excluded row has >=1 criterion; every retained row has 0
  for (r in row_names) {
    has_flag <- any(criteria_mat[r, ])
    if (isTRUE(excluded_rows[[r]]) && !has_flag) {
      stop("Excluded row '", r, "' in ", dataset, " (", batch_name, ", ", folder_id,
           ") has no exclusion criterion flagged")
    }
    if (!isTRUE(excluded_rows[[r]]) && has_flag) {
      stop("Retained row '", r, "' in ", dataset, " (", batch_name, ", ", folder_id,
           ") unexpectedly has an exclusion criterion flagged")
    }
  }

  list(
    excluded_rows = excluded_rows,
    excluded_cols = excluded_cols,
    excluded_col_reasons = excluded_col_reasons,
    criteria_mat = criteria_mat
  )
}

build_discrete_key <- function() {
  swatches <- data.frame(
    xmin = c(0.36, 0.52),
    xmax = c(0.382, 0.542),
    ymin = c(0.28, 0.28),
    ymax = c(0.72, 0.72),
    fill = c("#B7E4C7", "#F5B7B1"),
    stringsAsFactors = FALSE
  )
  labels <- data.frame(
    x = c(0.39, 0.55),
    y = c(0.50, 0.50),
    label = c("Included", "Excluded"),
    color = c("#1B4332", "#6E1115"),
    stringsAsFactors = FALSE
  )

  ggplot2::ggplot() +
    ggplot2::geom_rect(
      data = swatches,
      ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
      color = "grey60", linewidth = 0.3
    ) +
    ggplot2::scale_fill_identity() +
    ggplot2::geom_text(
      data = labels,
      ggplot2::aes(x = x, y = y, label = label, color = color),
      hjust = 0, vjust = 0.5, size = 3.2, fontface = "bold"
    ) +
    ggplot2::scale_color_identity() +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin = ggplot2::margin(0, 5, 2, 5))
}

render_annotated_bio_vs_batch_pdf <- function(counts_mat, dataset, batch_name, label_col,
                                              batch_title, lane, out_pdf, folder_id,
                                              expected_n = NULL, criteria_keep = NULL,
                                              plot_title = NULL, show_subtitle = TRUE) {
  batch_levels <- rownames(counts_mat)
  bio_levels <- colnames(counts_mat)
  total_n <- as.integer(sum(counts_mat))
  if (!is.null(expected_n) && total_n != as.integer(expected_n)) {
    stop("Unexpected sample count for ", dataset, " (", batch_title, "): expected ",
         expected_n, ", got ", total_n)
  }

  active_criteria <- if (is.null(criteria_keep)) CRITERION_NAMES else criteria_keep
  if (length(active_criteria) == 0L || !all(active_criteria %in% CRITERION_NAMES)) {
    stop("Invalid criteria_keep: ", paste(active_criteria, collapse = ", "))
  }

  row_totals <- rowSums(counts_mat)
  pct_mat <- matrix(0, nrow = nrow(counts_mat), ncol = ncol(counts_mat), dimnames = dimnames(counts_mat))
  nz <- row_totals > 0
  if (any(nz)) {
    pct_mat[nz, ] <- 100 * sweep(counts_mat[nz, , drop = FALSE], 1L, row_totals[nz], "/")
  }

  ann <- evaluate_exclusion_annotations(dataset, batch_name, counts_mat, folder_id)

  # Build long data frame for main heatmap (uniform discrete fills; 0 is strictly white)
  comp_df <- expand.grid(
    batch = batch_levels,
    biology = bio_levels,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  comp_df$n <- as.integer(as.vector(counts_mat))
  comp_df$pct_within_batch <- as.numeric(as.vector(pct_mat))
  comp_df$is_excluded <- ann$excluded_rows[comp_df$batch] | ann$excluded_cols[comp_df$biology]

  comp_df$tile_fill <- ifelse(
    comp_df$n == 0L,
    "#FFFFFF",
    ifelse(comp_df$is_excluded, "#F5B7B1", "#B7E4C7")
  )
  comp_df$text_color <- ifelse(
    comp_df$n == 0L,
    "#595959",
    ifelse(comp_df$is_excluded, "#6E1115", "#1B4332")
  )
  comp_df$label <- ifelse(
    comp_df$n == 0L, "0",
    sprintf("%d\n(%.0f%%)", comp_df$n, comp_df$pct_within_batch)
  )
  comp_df$biology <- factor(comp_df$biology, levels = bio_levels)

  format_bio_label <- function(xs) {
    vapply(xs, function(x) stringr::str_wrap(x, width = 22), character(1))
  }

  has_excluded_cols <- length(ann$excluded_col_reasons) > 0L

  p_main <- ggplot2::ggplot(comp_df, ggplot2::aes(x = biology, y = batch)) +
    ggplot2::geom_tile(ggplot2::aes(fill = tile_fill), color = "grey85", linewidth = 0.25) +
    ggplot2::scale_fill_identity() +
    ggplot2::geom_text(ggplot2::aes(label = label, color = text_color), size = 3) +
    ggplot2::scale_color_identity() +
    ggplot2::scale_x_discrete(limits = bio_levels, labels = format_bio_label) +
    ggplot2::scale_y_discrete(limits = rev(batch_levels)) +
    ggplot2::labs(x = label_col, y = batch_title) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(vjust = 1, lineheight = 0.95),
      plot.margin = ggplot2::margin(if (has_excluded_cols) 2 else 5, 6, 5, 5)
    )

  # Build long data frame for right-hand exclusion criteria matrix
  crit_sub <- ann$criteria_mat[, active_criteria, drop = FALSE]
  crit_df <- expand.grid(
    batch = batch_levels,
    criterion = active_criteria,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  crit_df$hit <- as.logical(as.vector(crit_sub))
  crit_df$fill_hex <- ifelse(crit_df$hit, "#FADBD8", "#F7F7F7")
  crit_df$mark <- ifelse(crit_df$hit, "X", "")
  crit_df$criterion <- factor(crit_df$criterion, levels = active_criteria)

  p_crit <- ggplot2::ggplot(crit_df, ggplot2::aes(x = criterion, y = batch)) +
    ggplot2::geom_tile(ggplot2::aes(fill = fill_hex), color = "grey85", linewidth = 0.25) +
    ggplot2::scale_fill_identity() +
    ggplot2::geom_text(
      ggplot2::aes(label = mark),
      color = "#922B21", fontface = "bold", size = 3.5
    ) +
    ggplot2::scale_y_discrete(limits = rev(batch_levels)) +
    ggplot2::labs(x = "Exclusion criteria", y = NULL) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(size = 8.5, vjust = 1, lineheight = 0.95),
      plot.margin = ggplot2::margin(if (has_excluded_cols) 2 else 5, 8, 5, 4)
    )

  p_key <- build_discrete_key()

  body_w_main <- max(4.8, length(bio_levels) * 1.6)
  body_w_crit <- max(1.9, 4.4 * (length(active_criteria) / length(CRITERION_NAMES)))
  body_h <- max(3.6, 1.4 + 0.42 * length(batch_levels))
  key_h <- 0.38

  if (has_excluded_cols) {
    top_df <- data.frame(
      biology = factor(bio_levels, levels = bio_levels),
      row_lab = "Group\nexclusion",
      is_excl = bio_levels %in% names(ann$excluded_col_reasons),
      reason = vapply(bio_levels, function(x) {
        if (x %in% names(ann$excluded_col_reasons)) ann$excluded_col_reasons[[x]] else ""
      }, character(1)),
      stringsAsFactors = FALSE
    )
    top_df$tile_fill <- ifelse(top_df$is_excl, "#F8D7DA", "#FFFFFF")

    p_top <- ggplot2::ggplot(top_df, ggplot2::aes(x = biology, y = row_lab)) +
      ggplot2::geom_tile(ggplot2::aes(fill = tile_fill), color = "grey85", linewidth = 0.25) +
      ggplot2::scale_fill_identity() +
      ggplot2::geom_text(
        ggplot2::aes(label = reason),
        color = "#6E1115", fontface = "bold", size = 2.9, lineheight = 0.95
      ) +
      ggplot2::scale_x_discrete(limits = bio_levels) +
      ggplot2::labs(x = NULL, y = NULL) +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(
        panel.grid = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank(),
        axis.title.x = ggplot2::element_blank(),
        axis.title.y = ggplot2::element_blank(),
        axis.text.y = ggplot2::element_text(
          size = 8.5, face = "bold", color = "#6E1115", lineheight = 0.95
        ),
        plot.margin = ggplot2::margin(5, 6, 2, 5)
      )

    top_h <- 0.62
    p_grid <- patchwork::wrap_plots(
      p_top, patchwork::plot_spacer(),
      p_main, p_crit,
      ncol = 2L,
      widths = c(body_w_main, body_w_crit),
      heights = c(top_h, body_h)
    )
    full_plot <- patchwork::wrap_plots(
      p_grid, p_key,
      ncol = 1L,
      heights = c(top_h + body_h, key_h)
    )
    total_h <- max(5.4, 2.95 + 0.42 * length(batch_levels))
  } else {
    p_body <- patchwork::wrap_plots(p_main, p_crit, ncol = 2L, widths = c(body_w_main, body_w_crit))
    full_plot <- patchwork::wrap_plots(p_body, p_key, ncol = 1L, heights = c(body_h, key_h))
    total_h <- max(4.9, 2.45 + 0.42 * length(batch_levels))
  }

  full_plot <- full_plot +
    patchwork::plot_annotation(
      title = if (is.null(plot_title)) paste0(dataset, " - ", lane, " (n = ", total_n, " samples)") else plot_title,
      subtitle = if (isTRUE(show_subtitle)) paste0(batch_title, " versus ", label_col) else NULL,
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(size = 12, face = "bold"),
        plot.subtitle = ggplot2::element_text(size = 10)
      )
    )

  pdf_width <- if (length(active_criteria) < length(CRITERION_NAMES)) {
    max(11.5, 16 - 0.65 * (length(CRITERION_NAMES) - length(active_criteria)))
  } else {
    16
  }

  dir.create(dirname(out_pdf), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(out_pdf, full_plot, width = pdf_width, height = total_h, units = "in", device = "pdf")
  if (!file.exists(out_pdf) || file.info(out_pdf)$size <= 0L) {
    stop("Empty bio/batch heatmap output: ", out_pdf)
  }
  invisible(out_pdf)
}

read_verified_counts_matrix_from_csv <- function(counts_csv, composition_csv, expected_n) {
  verify_sidecar_md5_size(counts_csv)
  verify_sidecar_md5_size(composition_csv)

  counts_df <- utils::read.csv(
    counts_csv, check.names = FALSE, stringsAsFactors = FALSE, na.strings = character(0)
  )
  composition <- utils::read.csv(
    composition_csv, check.names = FALSE, stringsAsFactors = FALSE, na.strings = character(0)
  )
  if (!"batch_level" %in% names(counts_df) || ncol(counts_df) < 2L || nrow(counts_df) < 1L) {
    stop("Invalid counts CSV structure: ", counts_csv)
  }
  counts_mat <- as.matrix(counts_df[, -1L, drop = FALSE])
  storage.mode(counts_mat) <- "numeric"
  rownames(counts_mat) <- as.character(counts_df$batch_level)
  colnames(counts_mat) <- colnames(counts_df)[-1L]

  total_n <- as.integer(sum(counts_mat))
  comp_n <- as.integer(sum(as.numeric(composition$n)))
  if (total_n != comp_n) {
    stop("Composition sum (", comp_n, ") != counts sum (", total_n, ") for ", counts_csv)
  }
  if (total_n != as.integer(expected_n)) {
    stop("Unexpected sample count in ", counts_csv, ": expected ", expected_n, ", got ", total_n)
  }
  counts_mat
}

read_verified_feather <- function(path, expected_n) {
  verify_sidecar_md5_size(path)
  df <- as.data.frame(arrow::read_feather(path))
  if (nrow(df) != as.integer(expected_n)) {
    stop("Unexpected sample count in ", path, ": expected ", expected_n, ", got ", nrow(df))
  }
  df
}

render_from_metadata_and_write_tables <- function(metadata, dataset, label_col, batch_cols,
                                                  plot_root, table_root, lane, folder_id, expected_n) {
  tables <- batch_biology_tables(metadata, label_col, batch_cols)
  dir.create(plot_root, recursive = TRUE, showWarnings = FALSE)
  dir.create(table_root, recursive = TRUE, showWarnings = FALSE)

  for (name in names(tables)) {
    counts <- tables[[name]]
    counts_mat <- as.matrix(counts)
    storage.mode(counts_mat) <- "numeric"
    stem <- paste0(dataset, "_bio_vs_", name)

    wide <- data.frame(batch_level = rownames(counts), as.data.frame.matrix(counts), check.names = FALSE)
    write_batch_analysis_table(wide, file.path(table_root, paste0(stem, "_counts.csv")))
    composition <- as.data.frame(counts, responseName = "n", stringsAsFactors = FALSE)
    composition$pct_within_batch <- as.vector(100 * sweep(counts, 1L, rowSums(counts), "/"))
    composition$pct_within_biology <- as.vector(100 * sweep(counts, 2L, colSums(counts), "/"))
    write_batch_analysis_table(composition, file.path(table_root, paste0(stem, "_composition.csv")))

    batch_name <- if (name == "batch_combined") {
      "combined"
    } else {
      substring(name, nchar("batch_") + 1L)
    }
    batch_title <- if (name == "batch_combined") {
      paste(unlist(batch_cols, use.names = FALSE), collapse = " + ")
    } else {
      batch_name
    }

    render_annotated_bio_vs_batch_pdf(
      counts_mat = counts_mat,
      dataset = dataset,
      batch_name = batch_name,
      label_col = label_col,
      batch_title = batch_title,
      lane = lane,
      out_pdf = file.path(plot_root, paste0(stem, ".pdf")),
      folder_id = folder_id,
      expected_n = expected_n
    )
  }
  invisible(tables)
}

# Paths
out_base <- file.path(getwd(), "plots", "batch_effect_bio_vs_batch_pre_filtering")
dir_01 <- file.path(out_base, "01_pre_confounding_baseline")
dir_02 <- file.path(out_base, "02_unfiltered_ge500_9cohorts")
dir_03 <- file.path(out_base, "03_unfiltered_ge500_with_excluded_candidates")

derived_base <- file.path(getwd(), "data", "derived", "batch_effect_bio_vs_batch_pre_filtering")
tables_02 <- file.path(derived_base, "02_unfiltered_ge500_9cohorts")
tables_03 <- file.path(derived_base, "03_unfiltered_ge500_with_excluded_candidates")

csv_source_root <- file.path(getwd(), "data", "batch_effect", "bio_vs_batch", "tables")
unc_meta_root <- file.path(getwd(), "data", "batch_effect", "uncorrected", "metadata")
unc_final_meta_root <- file.path(getwd(), "data", "batch_effect", "uncorrected_final", "metadata")

dir.create(dir_01, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_02, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_03, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_02, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_03, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Folder 1: 01_pre_confounding_baseline (16 PDFs from Nov 5-8 CSV tables)
# ---------------------------------------------------------------------------
cat("Generating Folder 1: 01_pre_confounding_baseline ...\n")
specs_01 <- list(
  list(stem = "Alzheimer_bio_vs_batch_assay", dataset = "Alzheimer", batch_name = "assay",
       label_col = "Cognitive status", batch_title = "assay",
       lane = "pre-confounding baseline", expected_n = 104L),
  list(stem = "Alzheimer_bio_vs_batch_sex", dataset = "Alzheimer", batch_name = "sex",
       label_col = "Cognitive status", batch_title = "sex",
       lane = "pre-confounding baseline", expected_n = 104L),
  list(stem = "Alzheimer_bio_vs_batch_combined", dataset = "Alzheimer", batch_name = "combined",
       label_col = "Cognitive status", batch_title = "assay + sex",
       lane = "pre-confounding baseline", expected_n = 104L),
  list(stem = "Breast_cancer_bio_vs_batch_assay", dataset = "Breast_cancer", batch_name = "assay",
       label_col = "disease", batch_title = "assay",
       lane = "pre-confounding baseline", expected_n = 165L),
  list(stem = "Breast_cancer_bio_vs_batch_suspension_dissociation_time", dataset = "Breast_cancer",
       batch_name = "suspension_dissociation_time",
       label_col = "disease", batch_title = "suspension_dissociation_time",
       lane = "pre-confounding baseline", expected_n = 165L),
  list(stem = "Breast_cancer_bio_vs_batch_combined", dataset = "Breast_cancer", batch_name = "combined",
       label_col = "disease", batch_title = "assay + suspension_dissociation_time",
       lane = "pre-confounding baseline", expected_n = 165L),
  list(stem = "Covid19_PBMC_bio_vs_batch_datasets", dataset = "Covid19_PBMC", batch_name = "datasets",
       label_col = "CoVID-19 severity", batch_title = "datasets",
       lane = "pre-confounding baseline", expected_n = 111L),
  list(stem = "Diabetes_bio_vs_batch_dataset", dataset = "Diabetes", batch_name = "dataset",
       label_col = "disease", batch_title = "dataset",
       lane = "pre-confounding baseline", expected_n = 38L),
  list(stem = "Joanito_bio_vs_batch_seqtec", dataset = "Joanito", batch_name = "seqtec",
       label_col = "sample.origin", batch_title = "seqtec",
       lane = "pre-confounding baseline", expected_n = 161L),
  list(stem = "Kidney_KPMP_full_bio_vs_batch_suspension_type", dataset = "Kidney_KPMP_full",
       batch_name = "suspension_type",
       label_col = "condition.l1", batch_title = "suspension_type",
       lane = "pre-confounding baseline", expected_n = 84L),
  list(stem = "Kidney_KPMP_full_bio_vs_batch_sex", dataset = "Kidney_KPMP_full", batch_name = "sex",
       label_col = "condition.l1", batch_title = "sex",
       lane = "pre-confounding baseline", expected_n = 84L),
  list(stem = "Kidney_KPMP_full_bio_vs_batch_combined", dataset = "Kidney_KPMP_full", batch_name = "combined",
       label_col = "condition.l1", batch_title = "suspension_type + sex",
       lane = "pre-confounding baseline", expected_n = 84L),
  list(stem = "Kidney_KPMP_full_bio_vs_batch_region.l1", dataset = "Kidney_KPMP_full", batch_name = "region.l1",
       label_col = "condition.l1", batch_title = "region.l1",
       lane = "pre-confounding baseline; anatomical region", expected_n = 84L),
  list(stem = "Lung_bio_vs_batch_dataset", dataset = "Lung", batch_name = "dataset",
       label_col = "disease", batch_title = "dataset",
       lane = "pre-confounding baseline", expected_n = 264L),
  list(stem = "Lupus_PBMC_bio_vs_batch_batch_cov", dataset = "Lupus_PBMC", batch_name = "batch_cov",
       label_col = "Status", batch_title = "batch_cov",
       lane = "pre-confounding baseline", expected_n = 260L),
  list(stem = "Stephenson_bio_vs_batch_Site", dataset = "Stephenson", batch_name = "Site",
       label_col = "Status", batch_title = "Site",
       lane = "pre-confounding baseline", expected_n = 123L)
)

for (spec in specs_01) {
  counts_mat <- read_verified_counts_matrix_from_csv(
    counts_csv = file.path(csv_source_root, paste0(spec$stem, "_counts.csv")),
    composition_csv = file.path(csv_source_root, paste0(spec$stem, "_composition.csv")),
    expected_n = spec$expected_n
  )
  render_annotated_bio_vs_batch_pdf(
    counts_mat = counts_mat,
    dataset = spec$dataset,
    batch_name = spec$batch_name,
    label_col = spec$label_col,
    batch_title = spec$batch_title,
    lane = spec$lane,
    out_pdf = file.path(dir_01, paste0(spec$stem, ".pdf")),
    folder_id = "01_pre_confounding_baseline",
    expected_n = spec$expected_n
  )
}

# ---------------------------------------------------------------------------
# Shared helper for Folder 2 and Folder 3 (9 core cohorts, >=500 cells)
# ---------------------------------------------------------------------------
generate_unfiltered_9cohorts <- function(plot_root, table_root, folder_id) {
  feather_specs <- list(
    list(dataset = "Breast_cancer", expected_n = 165L,
         label_col = "disease", batch_cols = c("assay", "suspension_dissociation_time")),
    list(dataset = "Covid19_PBMC", expected_n = 164L,
         label_col = "CoVID-19 severity", batch_cols = "datasets"),
    list(dataset = "Diabetes", expected_n = 56L,
         label_col = "disease", batch_cols = "dataset"),
    list(dataset = "Joanito", expected_n = 168L,
         label_col = "sample.origin", batch_cols = "seqtec"),
    list(dataset = "Kidney_KPMP_full", expected_n = 84L,
         label_col = "condition.l1", batch_cols = c("suspension_type", "sex")),
    list(dataset = "Lung", expected_n = 285L,
         label_col = "disease", batch_cols = "dataset"),
    list(dataset = "Stephenson", expected_n = 123L,
         label_col = "Status", batch_cols = "Site")
  )

  kidney_unc_ids <- NULL
  for (spec in feather_specs) {
    meta_path <- file.path(unc_meta_root, paste0(spec$dataset, "_sample_metadata.feather"))
    meta <- read_verified_feather(meta_path, spec$expected_n)
    if (spec$dataset == "Kidney_KPMP_full") {
      kidney_unc_ids <- as.character(meta$Sample)
    }
    render_from_metadata_and_write_tables(
      metadata = meta,
      dataset = spec$dataset,
      label_col = spec$label_col,
      batch_cols = spec$batch_cols,
      plot_root = plot_root,
      table_root = table_root,
      lane = "unfiltered >=500 cells",
      folder_id = folder_id,
      expected_n = spec$expected_n
    )
  }

  # Kidney_KPMP_full region.l1 (same 84 samples from uncorrected_final)
  kidney_uf_path <- file.path(unc_final_meta_root, "Kidney_KPMP_full_sample_metadata.feather")
  kidney_uf <- read_verified_feather(kidney_uf_path, 84L)
  if (!setequal(as.character(kidney_uf$Sample), kidney_unc_ids)) {
    stop("Kidney_KPMP_full Sample IDs mismatch between uncorrected and uncorrected_final feathers")
  }
  render_from_metadata_and_write_tables(
    metadata = kidney_uf,
    dataset = "Kidney_KPMP_full",
    label_col = "condition.l1",
    batch_cols = "region.l1",
    plot_root = plot_root,
    table_root = table_root,
    lane = "unfiltered >=500 cells; anatomical region",
    folder_id = folder_id,
    expected_n = 84L
  )

  # Alzheimer (n = 104, donor_id_assay unit)
  alzheimer_specs <- list(
    list(stem = "Alzheimer_bio_vs_batch_assay", batch_name = "assay", batch_title = "assay"),
    list(stem = "Alzheimer_bio_vs_batch_sex", batch_name = "sex", batch_title = "sex"),
    list(stem = "Alzheimer_bio_vs_batch_combined", batch_name = "combined", batch_title = "assay + sex")
  )
  for (spec in alzheimer_specs) {
    counts_mat <- read_verified_counts_matrix_from_csv(
      counts_csv = file.path(csv_source_root, paste0(spec$stem, "_counts.csv")),
      composition_csv = file.path(csv_source_root, paste0(spec$stem, "_composition.csv")),
      expected_n = 104L
    )
    render_annotated_bio_vs_batch_pdf(
      counts_mat = counts_mat,
      dataset = "Alzheimer",
      batch_name = spec$batch_name,
      label_col = "Cognitive status",
      batch_title = spec$batch_title,
      lane = "unfiltered >=500 cells (donor_id_assay)",
      out_pdf = file.path(plot_root, paste0(spec$stem, ".pdf")),
      folder_id = folder_id,
      expected_n = 104L
    )
  }

  # Lupus_PBMC (n = 260, authoritative majority_v1 batch assignments)
  lupus_mat <- read_verified_counts_matrix_from_csv(
    counts_csv = file.path(csv_source_root, "Lupus_PBMC_bio_vs_batch_batch_cov_counts.csv"),
    composition_csv = file.path(csv_source_root, "Lupus_PBMC_bio_vs_batch_batch_cov_composition.csv"),
    expected_n = 260L
  )
  render_annotated_bio_vs_batch_pdf(
    counts_mat = lupus_mat,
    dataset = "Lupus_PBMC",
    batch_name = "batch_cov",
    label_col = "Status",
    batch_title = "batch_cov",
    lane = "unfiltered >=500 cells (majority_v1)",
    out_pdf = file.path(plot_root, "Lupus_PBMC_bio_vs_batch_batch_cov.pdf"),
    folder_id = folder_id,
    expected_n = 260L
  )
}

cat("Generating Folder 2: 02_unfiltered_ge500_9cohorts ...\n")
generate_unfiltered_9cohorts(dir_02, tables_02, "02_unfiltered_ge500_9cohorts")

cat("Generating Folder 3: 03_unfiltered_ge500_with_excluded_candidates ...\n")
generate_unfiltered_9cohorts(dir_03, tables_03, "03_unfiltered_ge500_with_excluded_candidates")

excluded_specs <- list(
  list(dataset = "Myocardial_infarction", expected_n = 24L,
       label_col = "patient_group", batch_cols = c("batch", "patient")),
  list(dataset = "Parkinson", expected_n = 96L,
       label_col = "disease", batch_cols = "Brain_bank")
)
for (spec in excluded_specs) {
  meta_path <- file.path(unc_meta_root, paste0(spec$dataset, "_sample_metadata.feather"))
  meta <- read_verified_feather(meta_path, spec$expected_n)
  render_from_metadata_and_write_tables(
    metadata = meta,
    dataset = spec$dataset,
    label_col = spec$label_col,
    batch_cols = spec$batch_cols,
    plot_root = dir_03,
    table_root = tables_03,
    lane = "unfiltered >=500 cells; excluded candidate",
    folder_id = "03_unfiltered_ge500_with_excluded_candidates",
    expected_n = spec$expected_n
  )
}

# Dedicated compact-criteria Lung figure in Folder 3 (2 relevant criteria only)
lung_meta <- read_verified_feather(file.path(unc_meta_root, "Lung_sample_metadata.feather"), 285L)
lung_tables <- batch_biology_tables(lung_meta, "disease", "dataset")
lung_counts_mat <- as.matrix(lung_tables[["batch_dataset"]])
storage.mode(lung_counts_mat) <- "numeric"
render_annotated_bio_vs_batch_pdf(
  counts_mat = lung_counts_mat,
  dataset = "Lung",
  batch_name = "dataset",
  label_col = "Disease",
  batch_title = "Study / batch",
  lane = "unfiltered >=500 cells",
  out_pdf = file.path(dir_03, "Lung_bio_vs_batch_dataset_compact_criteria.pdf"),
  folder_id = "03_unfiltered_ge500_with_excluded_candidates",
  expected_n = 285L,
  criteria_keep = c("<2 bio\ngroups", "Imbalance\n(<20%/10%)"),
  plot_title = "Salcher",
  show_subtitle = FALSE
)
file.copy(
  file.path(dir_03, "Lung_bio_vs_batch_dataset_compact_criteria.pdf"),
  file.path(getwd(), "plots", "Supp_fig_35_Lung_confounding_criteria.pdf"),
  overwrite = TRUE
)

# ---------------------------------------------------------------------------
# Write DESCRIPTION.txt files
# ---------------------------------------------------------------------------
writeLines(c(
  "Pre-filtering bio-vs-batch sample-level heatmaps",
  "================================================",
  "",
  "This directory preserves three pre-filtering views of biological-versus-batch",
  "sample representation across multi-batch cohorts, generated locally without",
  "modifying plots/batch_effect_bio_vs_batch/ (which holds the Nov 10 post-confounding",
  "filtering plots) or any source metadata/tables.",
  "",
  "Visual encoding:",
  "  - Zero cells (n = 0): white (#FFFFFF) with muted dark-grey '0'.",
  "  - Retained non-zero cells (n > 0): uniform soft green (#B7E4C7) with dark-green text.",
  "  - Excluded non-zero cells (excluded batch row or excluded bio column, n > 0):",
  "    uniform soft red (#F5B7B1) with dark-red text.",
  "  - Top 'Group exclusion' annotation strip (cohorts with excluded bio groups only):",
  "    1-to-1 column-aligned above the main matrix with light-red (#F8D7DA) cells stating",
  "    the biological-group exclusion reason; bottom x-axis shows clean group names only.",
  "  - Right-hand 'Exclusion criteria' columns mark bold 'X' on light-red (#FADBD8) cells",
  "    where a batch row hits a rule: <2 bio groups | Min n < 2 | Imbalance (<20%/10%) |",
  "    No controls | Design / stratified | Cohort excluded.",
  "  - No color-gradient bars; compact discrete 'Included' / 'Excluded' swatch key at bottom.",
  "",
  "Subfolders:",
  "  1. 01_pre_confounding_baseline/ (16 PDFs)",
  "     Exact Nov 5-8 pre-confounding baseline tables that motivated the approved",
  "     confounding exclusions (notebooks/dataset_onboarding/README.md).",
  "  2. 02_unfiltered_ge500_9cohorts/ (16 PDFs)",
  "     Earliest unfiltered >=500-cell sample universe across the 9 candidate cohorts,",
  "     prior to both earlier non-confounding subsetting and confounding pre-filtering.",
  "  3. 03_unfiltered_ge500_with_excluded_candidates/ (21 PDFs: 20 standard + 1 compact Lung)",
  "     All 16 plots from Folder 2 plus the 2 excluded multi-batch candidate cohorts",
  "     (Myocardial_infarction, n = 24; Parkinson, n = 96), plus",
  "     Lung_bio_vs_batch_dataset_compact_criteria.pdf showing only the 2 relevant",
  "     exclusion-criteria columns (<2 bio groups, Imbalance (<20%/10%)).",
  "",
  "Sample count comparison across folders:",
  "  Cohort                 | 01_pre_conf | 02_unfilt_9 | 03_with_excl | Post-filtering (Nov 10)",
  "  -----------------------+-------------+-------------+--------------+------------------------",
  "  Alzheimer              |         104 |         104 |          104 | 101 (excl. 3 Reference)",
  "  Breast_cancer          |         165 |         165 |          165 |  33 (v3 + 12h/15m only)",
  "  Covid19_PBMC           |         111 |         164 |          164 |  44 (d02/d09/d13, <=30d)",
  "  Diabetes               |          38 |          56 |           56 | disabled",
  "  Joanito                |         161 |         168 |          168 | 124 (excl. LymphNode/Tumor-2)",
  "  Kidney_KPMP_full       |          84 |          84 |           84 |  80 (excl. 4 Papilla)",
  "  Lung                   |         264 |         285 |          285 |  80 (6 batches; excl. paper)",
  "  Lupus_PBMC             |         260 |         260 |          260 |  94 (7 pools, majority_only)",
  "  Stephenson             |         123 |         123 |          123 | 110 (excl. Sanger + 2 Ncl)",
  "  Myocardial_infarction  |           - |           - |           24 | excluded candidate",
  "  Parkinson              |           - |           - |           96 | excluded candidate",
  "",
  "Regeneration command:",
  "  pixi run -e default Rscript src/notebooks/generate_bio_vs_batch_pre_filtering_plots.R"
), file.path(out_base, "DESCRIPTION.txt"))

writeLines(c(
  "01_pre_confounding_baseline (16 PDFs, 9 cohorts)",
  "================================================",
  "",
  "Exact Nov 5-8 pre-confounding-filtering baseline matrices reconstructed directly",
  "from MD5-verified CSV tables in data/batch_effect/bio_vs_batch/tables/.",
  "These are the exact sample-level matrices that motivated the approved confounding",
  "pre-filtering rules documented in notebooks/dataset_onboarding/README.md (before",
  "the Nov 10 notebook run overwrote 10 of them in plots/batch_effect_bio_vs_batch/).",
  "",
  "Cohorts and sample counts:",
  "  - Alzheimer (n = 104, donor_id_assay; incl. 3 Reference): assay, sex, combined",
  "  - Breast_cancer (n = 165): assay, suspension_dissociation_time, combined",
  "  - Covid19_PBMC (n = 111, acute day <= 30 + control across 13 datasets): datasets",
  "  - Diabetes (n = 38, Normal + T2D across 9 datasets): dataset",
  "  - Joanito (n = 161, Normal/Tumor/Tumor-2; LymphNode excluded): seqtec",
  "  - Kidney_KPMP_full (n = 84; incl. 4 Papilla): suspension_type, sex, combined, region.l1",
  "  - Lung (n = 264, 10x + lung across 20 datasets; COPD excluded): dataset",
  "  - Lupus_PBMC (n = 260, all 23 pools, majority_v1 assignments): batch_cov",
  "  - Stephenson (n = 123; incl. 11 Sanger + 2 Ncl T-cell-less samples): Site"
), file.path(dir_01, "DESCRIPTION.txt"))

writeLines(c(
  "02_unfiltered_ge500_9cohorts (16 PDFs, 9 cohorts)",
  "=================================================",
  "",
  "Earliest unfiltered >=500-cell sample universe across the 9 multi-batch candidate",
  "cohorts, prior to BOTH earlier domain/non-confounding subsetting (commit e9ee50a)",
  "and Nov 8 confounding pre-filtering (commit 1b6969e).",
  "",
  "Differences relative to 01_pre_confounding_baseline:",
  "  - Covid19_PBMC: n = 164 (+53 convalescent day > 30 samples, incl. d10)",
  "  - Diabetes: n = 56 (+12 endocrine pancreas disorder, +6 type 1 diabetes mellitus)",
  "  - Joanito: n = 168 (+7 LymphNode samples in 5' seq)",
  "  - Lung: n = 285 (+21 COPD samples in Adams_Kaminski_2020)",
  "",
  "Unchanged counts vs Folder 1 (with provenance notes):",
  "  - Alzheimer: n = 104 using donor_id_assay sample units (83 unique donors, 21",
  "    sequenced on both assays; sourced from verified bio_vs_batch/tables/ CSVs).",
  "  - Breast_cancer: n = 165 (data/batch_effect/uncorrected/metadata/).",
  "  - Kidney_KPMP_full: n = 84 (uncorrected/metadata/ for suspension_type/sex/combined;",
  "    uncorrected_final/metadata/ for identical 84-sample region.l1 diagnostic).",
  "  - Lupus_PBMC: n = 260 using authoritative majority_v1 pool assignments (sourced",
  "    from verified bio_vs_batch/tables/ CSVs; matches datasets.json majority_v1 policy).",
  "  - Stephenson: n = 123 (data/batch_effect/uncorrected/metadata/).",
  "",
  "Derived CSV tables for feather-backed cohorts are saved under:",
  "  data/derived/batch_effect_bio_vs_batch_pre_filtering/02_unfiltered_ge500_9cohorts/"
), file.path(dir_02, "DESCRIPTION.txt"))

writeLines(c(
  "03_unfiltered_ge500_with_excluded_candidates (21 PDFs, 11 cohorts)",
  "==================================================================",
  "",
  "Contains all 16 plots from 02_unfiltered_ge500_9cohorts (earliest unfiltered",
  ">=500-cell sample universe across the 9 cohorts) PLUS 4 plots for the 2 excluded",
  "candidate multi-batch cohorts from data/batch_effect/uncorrected/metadata/,",
  "PLUS 1 dedicated compact-criteria Lung figure:",
  "",
  "  - Lung_bio_vs_batch_dataset_compact_criteria.pdf (n = 285):",
  "    Compact-criteria Lung matrix retaining only the 2 relevant right-hand",
  "    exclusion-criteria columns (<2 bio groups, Imbalance (<20%/10%)).",
  "  - Myocardial_infarction (n = 24; batch, patient, combined vs patient_group):",
  "    Excluded due to small sample count (24 samples / 19 donors) and",
  "    biological-technical confounding (NOTES.md).",
  "  - Parkinson (n = 96; Brain_bank vs disease):",
  "    Excluded due to brain multi-tissue structure with weak overall separation",
  "    and biological/technical confounding (NOTES.md).",
  "",
  "Legacy artificial CombinedPBMC (merged Kang + Stephenson) is intentionally omitted.",
  "",
  "Derived CSV tables for feather-backed cohorts are saved under:",
  "  data/derived/batch_effect_bio_vs_batch_pre_filtering/03_unfiltered_ge500_with_excluded_candidates/"
), file.path(dir_03, "DESCRIPTION.txt"))

cat("Done. Generated:\n")
cat("  01_pre_confounding_baseline:", length(list.files(dir_01, pattern = "\\.pdf$")), "PDFs\n")
cat("  02_unfiltered_ge500_9cohorts:", length(list.files(dir_02, pattern = "\\.pdf$")), "PDFs\n")
cat("  03_unfiltered_ge500_with_excluded_candidates:", length(list.files(dir_03, pattern = "\\.pdf$")), "PDFs\n")
