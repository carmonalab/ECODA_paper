#!/usr/bin/env Rscript
# Focused regression test for geometric-mean per-(dataset, score) Rank_Score
# in build_funky_heatmap() / .funky_geomean_rank_scores().

if (basename(getwd()) == "tests") setwd("..")
source("src/utils/load_all_functions.R")
source("src/utils/evaluation_scores.R")

metrics <- evaluation_metrics()
stopifnot(length(metrics) == 5L)

# Synthetic 3-method x 2-dataset x 5-metric grid:
# - Method A is rank 1 on 9/10 cells and rank 2 on 1 cell.
# - Method B has one huge spike on (D1, anosim_score) so its arithmetic
#   min-max Overall_Score beats Method C, even though Method C beats Method B
#   on 9/10 individual (dataset, metric) cells (lower geometric mean rank).
rows <- list()
add_cell <- function(ds, sc, vals) {
  for (m in names(vals)) {
    rows[[length(rows) + 1L]] <<- data.frame(
      dataset = ds,
      view = "benchmark_analysis",
      evaluation_id = "primary",
      method = m,
      score = sc,
      value = vals[[m]],
      stringsAsFactors = FALSE
    )
  }
}

# Cell 1: B spikes to 1.0, A = 0.5, C = 0.0  -> ranks: B=1, A=2, C=3
add_cell("D1", metrics[1], c(A = 0.50, B = 1.00, C = 0.00))
# Remaining 9 cells: A = 1.0, C = 0.55, B = 0.50 -> ranks: A=1, C=2, B=3
for (i in 2:5) add_cell("D1", metrics[i], c(A = 1.00, B = 0.50, C = 0.55))
for (i in 1:5) add_cell("D2", metrics[i], c(A = 1.00, B = 0.50, C = 0.55))

frame <- do.call(rbind, rows)
methods <- c("A", "B", "C")
datasets <- c("D1", "D2")
grid <- frame[c("dataset", "view", "evaluation_id", "method", "score")]
names(grid)[4:5] <- c("method_key", "metric")

prepared <- prepare_benchmark_data(
  frame, NULL, methods,
  setNames(methods, methods),
  setNames(datasets, datasets),
  score_set = metrics,
  expected_grid = grid
)

overall <- prepared %>%
  dplyr::group_by(method) %>%
  dplyr::summarise(Overall_Score = mean(scaled_value), .groups = "drop")
overall_map <- setNames(overall$Overall_Score, overall$method)

# Verify arithmetic Overall_Score orders A > B > C (B's spike lifts B over C)
# Scaled values:
#   A: (0.5 + 9*1.0)/10 = 0.95
#   B: (1.0 + 9*0.0)/10 = 0.10
#   C: (0.0 + 9*0.1)/10 = 0.09
stopifnot(
  overall_map[["A"]] > overall_map[["B"]],
  overall_map[["B"]] > overall_map[["C"]]
)

ranks <- .funky_geomean_rank_scores(prepared)
geo_map <- setNames(ranks$geo_mean_rank, ranks$method)
score_map <- setNames(ranks$Rank_Score, ranks$method)

# Expected geometric mean ranks:
#   A: (2^1 * 1^9)^(1/10) = 2^(1/10)
#   C: (3^1 * 2^9)^(1/10)
#   B: (1^1 * 3^9)^(1/10)
exp_geo <- c(
  A = exp((log(2) + 9 * log(1)) / 10),
  C = exp((log(3) + 9 * log(2)) / 10),
  B = exp((log(1) + 9 * log(3)) / 10)
)
exp_score <- (max(exp_geo) - exp_geo) / (max(exp_geo) - min(exp_geo))

for (m in methods) {
  stopifnot(
    abs(geo_map[[m]] - exp_geo[[m]]) < 1e-12,
    abs(score_map[[m]] - exp_score[[m]]) < 1e-12
  )
}
# Crucially: C beats B on geometric mean rank despite losing on arithmetic Overall_Score,
# and Rank_Score is strictly non-linear (not equal to 0.5 for the middle method).
stopifnot(
  score_map[["A"]] == 1,
  score_map[["B"]] == 0,
  score_map[["C"]] > score_map[["B"]],
  abs(score_map[["C"]] - 0.5) > 0.05
)

# Constant-rank tie edge case: all methods identical -> Rank_Score == 0.5
tie_frame <- frame
tie_frame$value <- 0.42
tie_prepared <- prepare_benchmark_data(
  tie_frame, NULL, methods,
  setNames(methods, methods),
  setNames(datasets, datasets),
  score_set = metrics,
  expected_grid = grid
)
tie_ranks <- .funky_geomean_rank_scores(tie_prepared)
stopifnot(all(abs(tie_ranks$geo_mean_rank - 1) < 1e-12))
stopifnot(all(abs(tie_ranks$Rank_Score - 0.5) < 1e-12))

# End-to-end build_funky_heatmap(..., include_rank = TRUE) render check
out_dir <- tempfile("funky-geomean-test-")
dir.create(out_dir, recursive = TRUE)
on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

p <- build_funky_heatmap(
  df_results = frame,
  exec_times = NULL,
  filter_methods = methods,
  method_recode = setNames(methods, methods),
  dataset_recode = setNames(datasets, datasets),
  score_set = metrics,
  output_file = "test_geomean_rank.pdf",
  output_dir = out_dir,
  include_rank = TRUE,
  expected_grid = grid
)
pdf_path <- file.path(out_dir, "test_geomean_rank.pdf")
stopifnot(file.exists(pdf_path), file.info(pdf_path)$size > 0)

cat("test_funky_heatmap_geomean_rank: OK\n")
