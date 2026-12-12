# Shared strict contract for the uncorrected batch-effect analysis pass.
# Biological labels are evaluation metadata only; these helpers consume persisted
# distance artifacts and never rerun preprocessing or embedding methods.

.batch_stop <- function(...) {
  stop(..., call. = FALSE)
}

.batch_or <- function(x, y) {
  if (is.null(x) || length(x) == 0L || all(is.na(x))) y else x
}

.batch_nonblank <- function(x) {
  !is.na(x) && nzchar(trimws(as.character(x)))
}

.batch_values <- function(x) {
  value <- as.character(x)
  value[is.na(value) | trimws(value) %in% c("", "<NA>", "NA", "nan", "None")] <- NA_character_
  value
}

.batch_method_names <- function() {
  c(
    "ECODA_authors_HR",
    "ECODA_seuratres_2",
    "Pseudobulk_hvg2000",
    "GloScope_hvg2000_pcadims30",
    "MrVI_hvg2000",
    "PILOT_hvg2000",
    "QOT_hvg2000"
  )
}

.batch_join_warnings <- function(...) {
  values <- as.character(unlist(list(...), use.names = FALSE))
  values <- values[!is.na(values) & nzchar(values)]
  paste(unique(values), collapse = "; ")
}

batch_uncorrected_method_specs <- function() {
  specs <- list(
    ECODA_authors_HR = list(
      method = "ECODA_authors_HR",
      kind = "rds",
      relative_path = "results/{dataset}_batch_effect_uncorrected_composition.rds",
      bundle_key = "ECODA_authors_HR"
    ),
    ECODA_seuratres_2 = list(
      method = "ECODA_seuratres_2",
      kind = "rds",
      relative_path = "results/{dataset}_batch_effect_uncorrected_composition.rds",
      bundle_key = "ECODA_seuratres_2"
    ),
    Pseudobulk_hvg2000 = list(
      method = "Pseudobulk_hvg2000",
      kind = "rds",
      relative_path = "results/{dataset}_batch_effect_uncorrected_pseudobulk.rds",
      bundle_key = "Pseudobulk_hvg2000"
    ),
    GloScope_hvg2000_pcadims30 = list(
      method = "GloScope_hvg2000_pcadims30",
      kind = "rds",
      relative_path = "results/{dataset}_batch_effect_uncorrected_gloscope.rds",
      bundle_key = "GloScope_hvg2000_pcadims30"
    ),
    MrVI_hvg2000 = list(
      method = "MrVI_hvg2000",
      kind = "feather",
      relative_path = "embeddings/{dataset}_batch_effect_uncorrected_hvg2000_highres_mrvi_dists.feather"
    ),
    PILOT_hvg2000 = list(
      method = "PILOT_hvg2000",
      kind = "feather",
      relative_path = "embeddings/{dataset}_batch_effect_uncorrected_hvg2000_highres_pilot_dists.feather"
    ),
    QOT_hvg2000 = list(
      method = "QOT_hvg2000",
      kind = "feather",
      relative_path = "embeddings/{dataset}_batch_effect_uncorrected_hvg2000_highres_qot_dists.feather"
    )
  )
  if (!identical(names(specs), .batch_method_names())) {
    .batch_stop("uncorrected method specification order changed")
  }
  specs
}

.batch_sidecar_fields <- function(path) {
  sidecar <- paste0(path, ".md5")
  if (!file.exists(sidecar) || file.info(sidecar)$size <= 0) {
    .batch_stop("missing checksum sidecar for ", path, ": ", sidecar)
  }
  lines <- readLines(sidecar, warn = FALSE)
  fields <- list()
  for (line in lines) {
    parts <- strsplit(line, "=", fixed = TRUE)[[1L]]
    if (length(parts) < 2L) next
    key <- parts[[1L]]
    if (key %in% c("MD5", "SIZE", "PATH")) {
      if (!is.null(fields[[key]])) .batch_stop("duplicate ", key, " in checksum sidecar: ", sidecar)
      fields[[key]] <- paste(parts[-1L], collapse = "=")
    }
  }
  missing <- setdiff(c("MD5", "SIZE", "PATH"), names(fields))
  if (length(missing) > 0L) {
    .batch_stop("checksum sidecar missing fields ", paste(missing, collapse = ", "), ": ", sidecar)
  }
  fields
}

validate_batch_artifact <- function(path, kind = "artifact") {
  if (length(path) != 1L || is.na(path) || !nzchar(path)) {
    .batch_stop(kind, " path must be one non-empty string")
  }
  path <- normalizePath(path, mustWork = FALSE)
  if (!file.exists(path)) .batch_stop(kind, " is missing: ", path)
  info <- file.info(path)
  if (isTRUE(info$isdir) || is.na(info$size) || info$size <= 0) {
    .batch_stop(kind, " is a directory or empty: ", path)
  }
  fields <- .batch_sidecar_fields(path)
  actual_md5 <- unname(tools::md5sum(path))
  actual_size <- as.character(file.info(path)$size)
  if (!identical(as.character(fields$PATH), path)) {
    .batch_stop(kind, " PATH mismatch: recorded '", fields$PATH, "', expected '", path, "'")
  }
  if (!identical(tolower(as.character(fields$MD5)), tolower(actual_md5))) {
    .batch_stop(kind, " MD5 mismatch: ", path)
  }
  if (!identical(as.character(fields$SIZE), actual_size)) {
    .batch_stop(kind, " SIZE mismatch: ", path)
  }
  invisible(list(path = path, md5 = actual_md5, size = as.numeric(actual_size), kind = kind))
}

.batch_write_checksum <- function(path) {
  sidecar <- paste0(path, ".md5")
  tmp <- paste0(sidecar, ".tmp.", Sys.getpid(), ".", as.integer(stats::runif(1, 1, 1e9)))
  writeLines(c(
    paste0("MD5=", unname(tools::md5sum(path))),
    paste0("SIZE=", file.info(path)$size),
    paste0("PATH=", normalizePath(path, mustWork = FALSE))
  ), tmp)
  if (!file.rename(tmp, sidecar)) {
    if (file.exists(sidecar)) unlink(sidecar)
    if (!file.rename(tmp, sidecar)) {
      if (file.exists(tmp)) unlink(tmp)
      .batch_stop("could not atomically install checksum sidecar: ", sidecar)
    }
  }
  invisible(sidecar)
}

write_batch_metadata_sidecar <- function(
  metadata,
  path,
  expected_sample_ids = NULL
) {
  if (!is.data.frame(metadata)) metadata <- as.data.frame(metadata, stringsAsFactors = FALSE)
  if (!"Sample" %in% colnames(metadata)) .batch_stop("metadata sidecar requires Sample column")
  sample_ids <- as.character(metadata[["Sample"]])
  if (length(sample_ids) == 0L || anyNA(sample_ids) || any(!nzchar(trimws(sample_ids))) || anyDuplicated(sample_ids)) {
    .batch_stop("metadata sidecar Sample values must be unique and nonblank")
  }
  if (!is.null(expected_sample_ids) && !identical(sample_ids, as.character(expected_sample_ids))) {
    .batch_stop("metadata sidecar Sample order does not match expected sample IDs")
  }
  for (column in names(metadata)) {
    if (is.factor(metadata[[column]])) metadata[[column]] <- as.character(metadata[[column]])
    if (is.list(metadata[[column]])) .batch_stop("metadata sidecar column is list-valued: ", column)
  }
  path <- normalizePath(path, mustWork = FALSE)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp.", Sys.getpid(), ".", as.integer(stats::runif(1, 1, 1e9)))
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  arrow::write_feather(metadata, tmp)
  if (!file.exists(tmp) || file.info(tmp)$size <= 0) .batch_stop("empty metadata sidecar temporary file: ", tmp)
  if (!file.rename(tmp, path)) {
    if (file.exists(path)) unlink(path)
    if (!file.rename(tmp, path)) .batch_stop("could not atomically install metadata sidecar: ", path)
  }
  .batch_write_checksum(path)
  validate_batch_artifact(path, "metadata sidecar")
  invisible(path)
}

read_batch_metadata_sidecar <- function(path, expected_sample_ids, required_label) {
  validate_batch_artifact(path, "metadata sidecar")
  metadata <- tryCatch(
    arrow::read_feather(path),
    error = function(error) .batch_stop("malformed metadata sidecar ", path, ": ", conditionMessage(error))
  )
  metadata <- as.data.frame(metadata, stringsAsFactors = FALSE)
  if (!"Sample" %in% colnames(metadata)) .batch_stop("metadata sidecar lacks Sample: ", path)
  if (length(required_label) != 1L || is.na(required_label) || !nzchar(required_label)) {
    .batch_stop("required primary label is missing")
  }
  if (!required_label %in% colnames(metadata)) {
    .batch_stop("metadata sidecar lacks primary biological label '", required_label, "': ", path)
  }
  sample_ids <- as.character(metadata[["Sample"]])
  expected_sample_ids <- as.character(expected_sample_ids)
  if (length(sample_ids) == 0L || anyNA(sample_ids) || any(!nzchar(trimws(sample_ids))) || anyDuplicated(sample_ids)) {
    .batch_stop("metadata sidecar has invalid Sample values: ", path)
  }
  if (!identical(sample_ids, expected_sample_ids)) {
    .batch_stop("metadata sidecar Sample membership/order mismatch: ", path)
  }
  labels <- .batch_values(metadata[[required_label]])
  if (anyNA(labels)) .batch_stop("metadata sidecar primary biological label is incomplete: ", path)
  rownames(metadata) <- sample_ids
  metadata
}

.batch_py_list <- function(value) {
  if (is.null(value)) return(character())
  as.character(unlist(value, use.names = FALSE))
}

batch_candidate_registry <- function(config, dataset_order) {
  if (!requireNamespace("reticulate", quietly = TRUE)) .batch_stop("reticulate is required for the onboarding registry")
  if (is.null(dataset_order)) .batch_stop("batch candidate registry requires a nonempty unique dataset order")
  dataset_order <- as.character(dataset_order)
  if (length(dataset_order) == 0L || anyNA(dataset_order) ||
      any(!nzchar(trimws(dataset_order))) || anyDuplicated(dataset_order)) {
    .batch_stop("batch candidate registry requires a nonempty unique dataset order")
  }
  spec_path <- normalizePath(file.path("notebooks", "dataset_onboarding", "dataset_specs.py"), mustWork = TRUE)
  spec_module <- reticulate::import_from_path(
    "dataset_specs",
    path = dirname(spec_path),
    convert = TRUE
  )
  authoritative_order <- as.character(spec_module$BATCH_EFFECT_DATASET_ORDER)
  historical_order <- identical(authoritative_order, dataset_order)
  # A twelve-row request is the historical contract and must retain its
  # authoritative order. Explicit subsets (including the final nine-row
  # order) preserve their caller order but still require registered columns.
  if (length(dataset_order) == length(authoritative_order) && !historical_order) {
    .batch_stop("dataset order does not match BATCH_EFFECT_DATASET_ORDER")
  }
  technical_specs <- spec_module$BATCH_EFFECT_SPECS
  technical_names <- names(technical_specs)
  active_names <- names(spec_module$DATASET_SPECS)
  if (historical_order) {
    if (!setequal(technical_names, dataset_order)) {
      .batch_stop("BATCH_EFFECT_SPECS does not cover exactly the twelve datasets")
    }
  } else if (any(!dataset_order %in% union(active_names, technical_names))) {
    missing <- dataset_order[!dataset_order %in% union(active_names, technical_names)]
    .batch_stop("selected dataset(s) are not covered by DATASET_SPECS or BATCH_EFFECT_SPECS: ", paste(missing, collapse = ", "))
  }
  rows <- list()
  row_index <- 0L
  for (dataset in dataset_order) {
    entry <- config[[dataset]]
    if (is.null(entry)) .batch_stop("datasets.json lacks batch-effect dataset: ", dataset)
    primary <- as.character(.batch_or(entry$label_col, ""))
    if (length(primary) != 1L || is.na(primary) || !nzchar(primary)) {
      .batch_stop(dataset, ": missing primary biological label in datasets.json")
    }
    full_spec <- spec_module$DATASET_SPECS[[dataset]]
    secondary <- character()
    if (!is.null(full_spec)) {
      bio_col <- as.character(.batch_or(full_spec$bio_col, ""))
      stable <- .batch_py_list(full_spec$sample_stable_cols)
      if (nzchar(bio_col)) secondary <- stable[stable != bio_col]
    }
    secondary <- unique(secondary[nzchar(secondary) & secondary != primary])
    technical <- unique(.batch_py_list(technical_specs[[dataset]]))
    technical <- technical[nzchar(technical) & technical != primary]
    secondary_kept <- secondary[!secondary %in% technical]
    candidates <- c(primary, secondary_kept, technical)
    candidate_class <- c(
      "biological_primary",
      rep("biological_secondary", length(secondary_kept)),
      rep("technical", length(technical))
    )
    ordered <- data.frame(
      dataset = dataset,
      candidate = candidates,
      candidate_class = candidate_class,
      is_primary = c(TRUE, rep(FALSE, length(candidates) - 1L)),
      is_secondary_biology = candidates %in% secondary,
      is_technical = candidates %in% technical,
      stringsAsFactors = FALSE
    )
    ordered$formula_alias <- paste0("batch_term_", seq_len(nrow(ordered)))
    row_index <- row_index + 1L
    rows[[row_index]] <- ordered
  }
  registry <- do.call(rbind, rows)
  rownames(registry) <- NULL
  registry
}

.batch_registry_for_dataset <- function(candidate_registry, dataset = NULL) {
  if (is.null(candidate_registry) || !is.data.frame(candidate_registry)) {
    .batch_stop("candidate registry must be a data.frame")
  }
  required <- c("candidate", "candidate_class", "is_primary", "formula_alias")
  missing <- setdiff(required, colnames(candidate_registry))
  if (length(missing) > 0L) .batch_stop("candidate registry lacks: ", paste(missing, collapse = ", "))
  if (!is.null(dataset)) {
    if (!"dataset" %in% colnames(candidate_registry)) .batch_stop("candidate registry lacks dataset")
    candidate_registry <- candidate_registry[candidate_registry$dataset == dataset, , drop = FALSE]
  }
  if (nrow(candidate_registry) == 0L) .batch_stop("candidate registry is empty")
  candidate_registry
}

.batch_method_path <- function(input_root, dataset, method_spec) {
  relative <- gsub("\\{dataset\\}", dataset, method_spec$relative_path, fixed = FALSE)
  normalizePath(file.path(input_root, relative), mustWork = FALSE)
}

.batch_validate_matrix <- function(matrix, expected_sample_ids, kind) {
  if (!is.matrix(matrix)) matrix <- as.matrix(matrix)
  storage.mode(matrix) <- "double"
  expected_sample_ids <- as.character(expected_sample_ids)
  if (nrow(matrix) != ncol(matrix) || nrow(matrix) != length(expected_sample_ids)) {
    .batch_stop(kind, " distance matrix is not square or has unexpected size")
  }
  row_ids <- rownames(matrix)
  col_ids <- colnames(matrix)
  if (is.null(row_ids) || is.null(col_ids) || anyNA(row_ids) || anyNA(col_ids) ||
      any(!nzchar(row_ids)) || any(!nzchar(col_ids)) || anyDuplicated(row_ids) || anyDuplicated(col_ids) ||
      !identical(as.character(row_ids), as.character(col_ids)) ||
      !identical(as.character(row_ids), expected_sample_ids)) {
    .batch_stop(kind, " distance matrix sample IDs/order mismatch")
  }
  if (any(!is.finite(matrix))) .batch_stop(kind, " distance matrix contains non-finite values")
  matrix
}

read_batch_method_dist <- function(input_root, dataset, method_spec, expected_sample_ids) {
  if (is.null(method_spec$kind) || is.null(method_spec$relative_path)) {
    .batch_stop("malformed method specification for ", method_spec$method)
  }
  path <- .batch_method_path(input_root, dataset, method_spec)
  validate_batch_artifact(path, paste0(method_spec$method, " artifact"))
  scores <- NULL
  if (identical(method_spec$kind, "rds")) {
    bundle <- tryCatch(readRDS(path), error = function(error) {
      .batch_stop("malformed RDS distance artifact ", path, ": ", conditionMessage(error))
    })
    result <- bundle[[method_spec$bundle_key]]
    if (is.null(result) || is.null(result$dist_mat)) {
      .batch_stop("RDS distance bundle lacks key ", method_spec$bundle_key, ": ", path)
    }
    matrix <- .batch_validate_matrix(as.matrix(result$dist_mat), expected_sample_ids, "RDS")
    scores <- result$scores
  } else if (identical(method_spec$kind, "feather")) {
    frame <- tryCatch(arrow::read_feather(path), error = function(error) {
      .batch_stop("malformed Feather distance artifact ", path, ": ", conditionMessage(error))
    })
    frame <- as.data.frame(frame, stringsAsFactors = FALSE)
    if (ncol(frame) < 2L) .batch_stop("Feather distance artifact lacks an index column: ", path)
    index <- as.character(frame[[ncol(frame)]])
    column_ids <- as.character(colnames(frame)[seq_len(ncol(frame) - 1L)])
    if (anyNA(index) || any(!nzchar(index)) || anyDuplicated(index) || !identical(column_ids, index)) {
      .batch_stop("Feather distance artifact columns/index are not in identical order: ", path)
    }
    matrix <- as.matrix(frame[, seq_len(ncol(frame) - 1L), drop = FALSE])
    storage.mode(matrix) <- "double"
    rownames(matrix) <- index
    colnames(matrix) <- index
    matrix <- .batch_validate_matrix(matrix, expected_sample_ids, "Feather")
  } else {
    .batch_stop("unsupported batch distance artifact kind: ", method_spec$kind)
  }
  list(
    method = as.character(method_spec$method),
    path = path,
    kind = as.character(method_spec$kind),
    matrix = matrix,
    dist_mat = stats::as.dist(matrix),
    sample_ids = rownames(matrix),
    scores = scores
  )
}

load_batch_uncorrected_dataset <- function(input_root, metadata_root, dataset, registry) {
  registry <- .batch_registry_for_dataset(registry, dataset)
  metadata_summary_path <- normalizePath(
    file.path(input_root, "results", paste0(dataset, "_batch_effect_uncorrected_metadata.rds")),
    mustWork = FALSE
  )
  validate_batch_artifact(metadata_summary_path, "metadata summary")
  summary <- tryCatch(readRDS(metadata_summary_path), error = function(error) {
    .batch_stop("malformed metadata summary ", metadata_summary_path, ": ", conditionMessage(error))
  })
  labels <- summary$labels
  if (is.null(labels) || is.null(names(labels)) || anyNA(names(labels)) || any(!nzchar(names(labels))) ||
      anyDuplicated(names(labels)) || anyNA(labels)) {
    .batch_stop(dataset, ": metadata summary labels are malformed")
  }
  sample_ids <- as.character(names(labels))
  if (!identical(as.integer(summary$n_samples), length(sample_ids))) {
    .batch_stop(dataset, ": metadata summary sample count mismatch")
  }
  metadata_path <- normalizePath(
    file.path(metadata_root, paste0(dataset, "_sample_metadata.feather")),
    mustWork = FALSE
  )
  metadata <- read_batch_metadata_sidecar(metadata_path, sample_ids, registry$candidate[registry$is_primary][[1L]])
  label_col <- registry$candidate[registry$is_primary][[1L]]
  if (!identical(.batch_values(metadata[[label_col]]), .batch_values(labels))) {
    .batch_stop(dataset, ": metadata sidecar labels do not match metadata summary")
  }
  specs <- batch_uncorrected_method_specs()
  methods <- lapply(specs, function(spec) read_batch_method_dist(input_root, dataset, spec, sample_ids))
  names(methods) <- names(specs)
  list(
    dataset = dataset,
    metadata = metadata,
    sample_ids = sample_ids,
    label_col = label_col,
    registry = registry,
    methods = methods,
    metadata_summary_path = metadata_summary_path,
    metadata_path = metadata_path,
    artifact_paths = vapply(methods, function(x) x$path, character(1))
  )
}

.batch_final_dataset_order <- function() {
  c(
    "Alzheimer",
    "Breast_cancer",
    "Covid19_PBMC",
    "Kidney_KPMP_full",
    "Diabetes",
    "Lupus_PBMC",
    "Lung",
    "Joanito",
    "Stephenson"
  )
}

.batch_final_method_names <- function() {
  c(.batch_method_names(), "ECODA_authors_HR_NULL")
}

.batch_manifest_root <- function(repository_root = getwd()) {
  if (length(repository_root) != 1L || is.na(repository_root) || !nzchar(repository_root)) {
    .batch_stop("repository_root must be one non-empty path")
  }
  normalizePath(repository_root, mustWork = TRUE)
}

.batch_manifest_resolve_path <- function(path, repository_root) {
  if (length(path) != 1L || is.na(path) || !nzchar(trimws(path))) {
    .batch_stop("manifest path must be one non-empty string")
  }
  path <- path.expand(path)
  path_components <- strsplit(path, "[/\\\\]", perl = TRUE)[[1L]]
  if (any(path_components == "..")) {
    .batch_stop("manifest path escapes repository root: ", path)
  }
  absolute <- grepl("^(/|[A-Za-z]:[\\\\/])", path)
  candidate <- normalizePath(
    if (absolute) path else file.path(repository_root, path),
    mustWork = FALSE
  )
  prefix <- paste0(repository_root, .Platform$file.sep)
  if (!identical(candidate, repository_root) && !startsWith(candidate, prefix)) {
    .batch_stop("manifest path escapes repository root: ", path)
  }
  candidate
}

.batch_split_physical_tsv <- function(line) {
  fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
  positions <- gregexpr("\t", line, fixed = TRUE)[[1L]]
  tab_count <- if (length(positions) == 1L && positions[[1L]] == -1L) 0L else length(positions)
  missing_trailing <- tab_count + 1L - length(fields)
  if (missing_trailing > 0L) fields <- c(fields, rep("", missing_trailing))
  fields
}

.batch_read_manifest_lines <- function(path, repository_root) {
  manifest_path <- normalizePath(path, mustWork = TRUE)
  lines <- readLines(manifest_path, warn = FALSE, encoding = "UTF-8")
  if (length(lines) < 2L) .batch_stop("final analysis manifest has no data rows: ", manifest_path)
  lines <- sub("\r$", "", lines)
  if (any(!nzchar(trimws(lines)))) {
    .batch_stop("final analysis manifest contains blank rows: ", manifest_path)
  }
  header <- strsplit(lines[[1L]], "\t", fixed = TRUE)[[1L]]
  metadata_header <- c(
    "dataset", "summary_lane", "feather_lane",
    "metadata_summary_path", "metadata_feather_path"
  )
  artifact_header <- c(
    "dataset", "method", "lane", "artifact_kind",
    "artifact_path", "bundle_key"
  )
  manifest_kind <- if (identical(header, metadata_header)) {
    "metadata"
  } else if (identical(header, artifact_header)) {
    "artifacts"
  } else {
    .batch_stop(
      "final analysis manifest header must be either ",
      paste(metadata_header, collapse = "\t"), " or ",
      paste(artifact_header, collapse = "\t")
    )
  }
  rows <- lapply(lines[-1L], .batch_split_physical_tsv)
  widths <- vapply(rows, length, integer(1L))
  if (any(widths != length(header))) {
    .batch_stop(
      "final analysis manifest has a row with the wrong physical field count (expected ",
      length(header), " columns, including the empty bundle-key field)"
    )
  }
  values <- do.call(rbind, rows)
  result <- as.data.frame(values, stringsAsFactors = FALSE, check.names = FALSE)
  colnames(result) <- header
  result[] <- lapply(result, as.character)
  attr(result, "manifest_kind") <- manifest_kind
  attr(result, "repository_root") <- repository_root
  result
}

.batch_validate_expected_manifest_vectors <- function(expected_datasets, expected_methods) {
  expected_datasets <- as.character(expected_datasets)
  expected_methods <- as.character(expected_methods)
  if (length(expected_datasets) == 0L || anyNA(expected_datasets) ||
      any(!nzchar(trimws(expected_datasets))) || anyDuplicated(expected_datasets)) {
    .batch_stop("final analysis expected dataset order must be nonempty and unique")
  }
  if (length(expected_methods) == 0L || anyNA(expected_methods) ||
      any(!nzchar(trimws(expected_methods))) || anyDuplicated(expected_methods)) {
    .batch_stop("final analysis expected method keys must be nonempty and unique")
  }
  list(datasets = expected_datasets, methods = expected_methods)
}

.batch_validate_manifest_paths <- function(frame, columns, repository_root) {
  for (column in columns) {
    values <- frame[[column]]
    if (anyNA(values) || any(!nzchar(trimws(values)))) {
      .batch_stop("final analysis manifest contains an empty ", column)
    }
    invisible(lapply(values, .batch_manifest_resolve_path, repository_root = repository_root))
  }
}
.batch_manifest_lane_roots <- function(repository_root) {
  # Production manifests are rooted below data/batch_effect.  The direct
  # fallback keeps the helper usable by isolated fixtures that provide
  # uncorrected/uncorrected_final directly below their temporary root.
  canonical_base <- normalizePath(
    file.path(repository_root, "data", "batch_effect"),
    mustWork = FALSE
  )
  canonical <- dir.exists(canonical_base) || file.exists(canonical_base)
  base <- if (canonical) canonical_base else repository_root
  roots <- c(
    legacy = normalizePath(file.path(base, "uncorrected"), mustWork = FALSE),
    final = normalizePath(file.path(base, "uncorrected_final"), mustWork = FALSE)
  )
  attr(roots, "canonical") <- canonical
  roots
}

.batch_manifest_path_under <- function(path, root) {
  identical(path, root) || startsWith(path, paste0(root, .Platform$file.sep))
}

.batch_validate_manifest_lane_paths <- function(
  frame,
  path_column,
  lane_column,
  repository_root
) {
  roots <- .batch_manifest_lane_roots(repository_root)
  canonical <- isTRUE(attr(roots, "canonical"))
  for (index in seq_len(nrow(frame))) {
    lane <- frame[[lane_column]][[index]]
    if (!lane %in% names(roots)) {
      .batch_stop("final analysis manifest has unsupported lane ", lane)
    }
    resolved <- .batch_manifest_resolve_path(
      frame[[path_column]][[index]],
      repository_root
    )
    expected_root <- roots[[lane]]
    if (.batch_manifest_path_under(resolved, expected_root)) next
    opposite <- roots[[if (identical(lane, "final")) "legacy" else "final"]]
    if (canonical || .batch_manifest_path_under(resolved, opposite)) {
      .batch_stop(
        "final analysis manifest ", path_column, " for lane ", lane,
        " must be under ", expected_root, ": ", resolved
      )
    }
    # Isolated unit fixtures may use placeholder paths outside their direct
    # lane roots; cross-lane paths are still rejected above.
  }
  invisible(NULL)
}

.batch_frozen_datasets <- function() {
  c("Breast_cancer", "Lupus_PBMC", "Stephenson")
}

.batch_changed_final_datasets <- function() {
  c("Alzheimer", "Covid19_PBMC", "Diabetes", "Joanito", "Lung")
}

.batch_validate_manifest_dataset_lanes <- function(frame, manifest_kind) {
  frozen <- .batch_frozen_datasets()
  changed <- .batch_changed_final_datasets()
  for (dataset in unique(frame$dataset)) {
    rows <- frame[frame$dataset == dataset, , drop = FALSE]
    if (manifest_kind == "metadata") {
      if (dataset %in% frozen &&
          (any(rows$summary_lane != "legacy") ||
           any(rows$feather_lane != "legacy"))) {
        .batch_stop(dataset, ": frozen cohorts may use only legacy metadata lanes")
      }
      if (dataset %in% changed &&
          (any(rows$summary_lane != "final") ||
           any(rows$feather_lane != "final"))) {
        .batch_stop(dataset, ": changed final targets may use only final metadata lanes")
      }
    } else if (manifest_kind == "artifacts") {
      if (dataset %in% frozen && any(rows$lane != "legacy")) {
        .batch_stop(dataset, ": frozen cohorts may use only legacy artifact lanes")
      }
      if (dataset %in% changed && any(rows$lane != "final")) {
        .batch_stop(dataset, ": changed final targets may use only final artifact lanes")
      }
    } else {
      .batch_stop("unsupported final analysis manifest kind: ", manifest_kind)
    }
  }
  invisible(NULL)
}

.batch_validate_final_composition_rows <- function(frame, repository_root) {
  if (!all(c("ECODA_authors_HR", "ECODA_seuratres_2", "ECODA_authors_HR_NULL") %in% frame$method)) {
    return(invisible(NULL))
  }
  datasets <- unique(frame$dataset)
  composition_methods <- c(
    "ECODA_authors_HR", "ECODA_seuratres_2", "ECODA_authors_HR_NULL"
  )
  expected_keys <- c(
    ECODA_authors_HR = "ECODA_authors_HR",
    ECODA_seuratres_2 = "ECODA_seuratres_2",
    ECODA_authors_HR_NULL = "ECODA_authors_HR_NULL"
  )
  for (dataset in datasets) {
    rows <- frame[frame$dataset == dataset, , drop = FALSE]
    selected <- rows[rows$method %in% composition_methods, , drop = FALSE]
    final_rows <- selected[selected$lane == "final", , drop = FALSE]
    if (nrow(final_rows) == 0L) next
    if (any(final_rows$artifact_kind != "rds_bundle") ||
        (dataset != "Kidney_KPMP_full" && nrow(final_rows) != length(composition_methods))) {
      .batch_stop(dataset, ": final composition/null rows must be shared rds_bundle rows")
    }
    for (index in seq_len(nrow(final_rows))) {
      method <- final_rows$method[[index]]
      if (!identical(final_rows$bundle_key[[index]], expected_keys[[method]])) {
        .batch_stop(dataset, ": final composition/null bundle keys are not explicit")
      }
    }
  }
  invisible(NULL)
}

.batch_validate_loaded_final_composition <- function(artifact_rows, repository_root, dataset) {
  composition_methods <- c(
    "ECODA_authors_HR", "ECODA_seuratres_2", "ECODA_authors_HR_NULL"
  )
  selected <- artifact_rows[artifact_rows$method %in% composition_methods, , drop = FALSE]
  final_rows <- selected[selected$lane == "final", , drop = FALSE]
  if (nrow(final_rows) == 0L) return(invisible(NULL))
  if (any(final_rows$artifact_kind != "rds_bundle") ||
      (dataset != "Kidney_KPMP_full" && nrow(final_rows) != length(composition_methods))) {
    .batch_stop(dataset, ": final composition/null rows must be shared rds_bundle rows")
  }
  expected_keys <- c(
    ECODA_authors_HR = "ECODA_authors_HR",
    ECODA_seuratres_2 = "ECODA_seuratres_2",
    ECODA_authors_HR_NULL = "ECODA_authors_HR_NULL"
  )
  for (index in seq_len(nrow(final_rows))) {
    method <- final_rows$method[[index]]
    if (!identical(final_rows$bundle_key[[index]], expected_keys[[method]])) {
      .batch_stop(dataset, ": final composition/null bundle keys are not explicit")
    }
  }
  if (dataset != "Kidney_KPMP_full") {
    resolved <- vapply(
      final_rows$artifact_path,
      .batch_manifest_resolve_path,
      character(1L),
      repository_root = repository_root
    )
    if (length(unique(resolved)) != 1L) {
      .batch_stop(dataset, ": final composition/null rows must share one physical RDS path")
    }
  }
  invisible(NULL)
}

read_batch_final_manifest <- function(
  path,
  expected_datasets = .batch_final_dataset_order(),
  expected_methods = .batch_final_method_names(),
  repository_root = getwd()
) {
  repository_root <- .batch_manifest_root(repository_root)
  expected <- .batch_validate_expected_manifest_vectors(expected_datasets, expected_methods)
  frame <- .batch_read_manifest_lines(path, repository_root)
  if (identical(attr(frame, "manifest_kind"), "metadata")) {
    if (!identical(colnames(frame), c(
      "dataset", "summary_lane", "feather_lane",
      "metadata_summary_path", "metadata_feather_path"
    ))) {
      .batch_stop("malformed final analysis metadata manifest columns")
    }
    if (!identical(frame$dataset, expected$datasets)) {
      .batch_stop("final analysis metadata manifest dataset order does not match the exact expected order")
    }
    allowed_lanes <- c("legacy", "final")
    if (any(!frame$summary_lane %in% allowed_lanes) ||
        any(!frame$feather_lane %in% allowed_lanes)) {
      .batch_stop("final analysis metadata manifest lanes must be legacy or final")
    }
    .batch_validate_manifest_paths(
      frame,
      c("metadata_summary_path", "metadata_feather_path"),
      repository_root
    )
    .batch_validate_manifest_lane_paths(
      frame,
      "metadata_summary_path",
      "summary_lane",
      repository_root
    )
    .batch_validate_manifest_lane_paths(
      frame,
      "metadata_feather_path",
      "feather_lane",
      repository_root
    )
    .batch_validate_manifest_dataset_lanes(frame, "metadata")
  } else {
    if (!identical(colnames(frame), c(
      "dataset", "method", "lane", "artifact_kind",
      "artifact_path", "bundle_key"
    ))) {
      .batch_stop("malformed final analysis artifact manifest columns")
    }
    expected_dataset_rows <- rep(expected$datasets, each = length(expected$methods))
    expected_method_rows <- rep(expected$methods, times = length(expected$datasets))
    if (!identical(frame$dataset, expected_dataset_rows) ||
        !identical(frame$method, expected_method_rows)) {
      .batch_stop("final analysis artifact manifest dataset/method order is not exact")
    }
    allowed_lanes <- c("legacy", "final")
    allowed_kinds <- c("rds_bundle", "standalone_scores", "distance_feather")
    if (any(!frame$lane %in% allowed_lanes) || any(!frame$artifact_kind %in% allowed_kinds)) {
      .batch_stop("final analysis artifact manifest has an unsupported lane or artifact kind")
    }
    .batch_validate_manifest_paths(frame, "artifact_path", repository_root)
    .batch_validate_manifest_lane_paths(
      frame,
      "artifact_path",
      "lane",
      repository_root
    )
    .batch_validate_manifest_dataset_lanes(frame, "artifacts")
    if (anyNA(frame$bundle_key)) .batch_stop("final analysis artifact bundle_key must be physical, not NA")
    distance_rows <- frame$artifact_kind == "distance_feather"
    if (any(frame$bundle_key[distance_rows] != "")) {
      .batch_stop("distance_feather rows must carry an explicit empty bundle_key field")
    }
    standalone_rows <- frame$artifact_kind == "standalone_scores"
    if (any(frame$bundle_key[standalone_rows] != "scores")) {
      .batch_stop("standalone_scores rows must use the explicit scores bundle key")
    }
    rds_rows <- frame$artifact_kind == "rds_bundle"
    if (any(!nzchar(trimws(frame$bundle_key[rds_rows])))) {
      .batch_stop("rds_bundle rows require a non-empty bundle_key")
    }
    known_keys <- c(
      ECODA_authors_HR = "ECODA_authors_HR",
      ECODA_seuratres_2 = "ECODA_seuratres_2",
      Pseudobulk_hvg2000 = "Pseudobulk_hvg2000",
      GloScope_hvg2000_pcadims30 = "GloScope_hvg2000_pcadims30"
    )
    for (method in names(known_keys)) {
      selected <- frame$method == method
      if (any(frame$artifact_kind[selected] != "rds_bundle") ||
          any(frame$bundle_key[selected] != known_keys[[method]])) {
        .batch_stop(method, ": artifact manifest has an invalid rds_bundle key/kind")
      }
    }
    distance_methods <- c("MrVI_hvg2000", "PILOT_hvg2000", "QOT_hvg2000")
    selected_distance <- frame$method %in% distance_methods
    if (any(frame$artifact_kind[selected_distance] != "distance_feather") ||
        any(frame$bundle_key[selected_distance] != "")) {
      .batch_stop("distance methods must use distance_feather rows with an empty bundle_key")
    }
    if (any(standalone_rows & frame$method != "ECODA_authors_HR_NULL")) {
      .batch_stop("only ECODA_authors_HR_NULL may use standalone_scores")
    }
    null_rows <- frame$method == "ECODA_authors_HR_NULL"
    if (any(frame$lane[null_rows] == "final" &
            (frame$artifact_kind[null_rows] != "rds_bundle" |
             frame$bundle_key[null_rows] != "ECODA_authors_HR_NULL"))) {
      .batch_stop("final ECODA_authors_HR_NULL must select its composition rds_bundle key")
    }
    if (any(frame$lane[null_rows] == "legacy" &
            !((frame$artifact_kind[null_rows] == "standalone_scores" &
               frame$bundle_key[null_rows] == "scores") |
              (frame$artifact_kind[null_rows] == "rds_bundle" &
               frame$bundle_key[null_rows] == "ECODA_authors_HR_NULL")))) {
      .batch_stop("legacy ECODA_authors_HR_NULL must select scores or its explicit RDS bundle key")
    }
    .batch_validate_final_composition_rows(frame, repository_root)
  }
  frame
}

.batch_manifest_frame <- function(manifest, expected_kind, repository_root = NULL) {
  if (is.character(manifest) && length(manifest) == 1L) {
    root_argument <- if (is.null(repository_root)) getwd() else repository_root
    manifest <- read_batch_final_manifest(
      manifest,
      repository_root = root_argument
    )
  }
  if (!is.data.frame(manifest)) .batch_stop("final analysis manifest must be a data.frame or manifest path")
  actual_kind <- attr(manifest, "manifest_kind")
  if (!identical(actual_kind, expected_kind)) {
    .batch_stop("expected a ", expected_kind, " final analysis manifest")
  }
  root <- attr(manifest, "repository_root")
  if (is.null(repository_root)) repository_root <- root
  if (is.null(repository_root)) repository_root <- getwd()
  repository_root <- .batch_manifest_root(repository_root)
  list(frame = manifest, root = repository_root)
}

.batch_read_manifest_summary <- function(path, dataset, strict_checksum) {
  path <- normalizePath(path, mustWork = FALSE)
  if (strict_checksum) validate_batch_artifact(path, paste0(dataset, " metadata summary"))
  summary <- tryCatch(
    readRDS(path),
    error = function(error) {
      .batch_stop("malformed ", dataset, " metadata summary ", path, ": ", conditionMessage(error))
    }
  )
  labels <- summary$labels
  if (is.null(labels) || is.null(names(labels)) || anyNA(names(labels)) ||
      any(!nzchar(names(labels))) || anyDuplicated(names(labels)) || anyNA(labels)) {
    .batch_stop(dataset, ": metadata summary labels are malformed")
  }
  sample_ids <- as.character(names(labels))
  n_samples <- suppressWarnings(as.integer(summary$n_samples))
  if (length(n_samples) != 1L || is.na(n_samples) || !identical(n_samples, length(sample_ids))) {
    .batch_stop(dataset, ": metadata summary sample count mismatch")
  }
  list(summary = summary, labels = labels, sample_ids = sample_ids, path = path)
}

.batch_read_manifest_metadata <- function(path, expected_sample_ids, required_label, strict_checksum) {
  path <- normalizePath(path, mustWork = FALSE)
  if (strict_checksum) validate_batch_artifact(path, "final metadata Feather")
  metadata <- tryCatch(
    arrow::read_feather(path),
    error = function(error) {
      .batch_stop("malformed metadata Feather ", path, ": ", conditionMessage(error))
    }
  )
  metadata <- as.data.frame(metadata, stringsAsFactors = FALSE)
  if (!"Sample" %in% colnames(metadata)) .batch_stop("metadata Feather lacks Sample: ", path)
  if (length(required_label) != 1L || is.na(required_label) || !nzchar(required_label)) {
    .batch_stop("required primary label is missing")
  }
  if (!required_label %in% colnames(metadata)) {
    .batch_stop("metadata Feather lacks primary biological label '", required_label, "': ", path)
  }
  sample_ids <- as.character(metadata[["Sample"]])
  expected_sample_ids <- as.character(expected_sample_ids)
  if (length(sample_ids) == 0L || anyNA(sample_ids) ||
      any(!nzchar(trimws(sample_ids))) || anyDuplicated(sample_ids) ||
      !identical(sample_ids, expected_sample_ids)) {
    .batch_stop("metadata Feather Sample membership/order mismatch: ", path)
  }
  labels <- .batch_values(metadata[[required_label]])
  if (anyNA(labels)) .batch_stop("metadata Feather primary biological label is incomplete: ", path)
  rownames(metadata) <- sample_ids
  metadata
}

.batch_read_manifest_rds_bundle <- function(
  row,
  expected_sample_ids,
  strict_checksum,
  require_distance = TRUE
) {
  path <- normalizePath(row$artifact_path, mustWork = FALSE)
  if (strict_checksum) validate_batch_artifact(path, paste0(row$method, " final RDS"))
  bundle <- tryCatch(
    readRDS(path),
    error = function(error) {
      .batch_stop("malformed RDS artifact ", path, ": ", conditionMessage(error))
    }
  )
  key <- row$bundle_key
  if (!is.list(bundle) || is.null(names(bundle)) || !key %in% names(bundle)) {
    .batch_stop(row$method, ": RDS bundle lacks explicit key ", key, ": ", path)
  }
  result <- bundle[[key]]
  matrix <- NULL
  dist_mat <- NULL
  scores <- NULL
  if (require_distance) {
    if (!is.list(result) || is.null(result$dist_mat)) {
      .batch_stop(row$method, ": RDS bundle key ", key, " lacks dist_mat: ", path)
    }
    matrix <- .batch_validate_matrix(
      as.matrix(result$dist_mat),
      expected_sample_ids,
      paste0(row$method, " RDS")
    )
    dist_mat <- stats::as.dist(matrix)
    scores <- result$scores
  }
  list(
    method = row$method,
    path = path,
    kind = "rds_bundle",
    artifact_kind = row$artifact_kind,
    bundle_key = key,
    lane = row$lane,
    matrix = matrix,
    dist_mat = dist_mat,
    sample_ids = if (is.null(matrix)) NULL else rownames(matrix),
    scores = scores
  )
}

.batch_read_manifest_distance_feather <- function(row, expected_sample_ids, strict_checksum) {
  path <- normalizePath(row$artifact_path, mustWork = FALSE)
  if (strict_checksum) validate_batch_artifact(path, paste0(row$method, " final Feather"))
  frame <- tryCatch(
    arrow::read_feather(path),
    error = function(error) {
      .batch_stop("malformed Feather distance artifact ", path, ": ", conditionMessage(error))
    }
  )
  frame <- as.data.frame(frame, stringsAsFactors = FALSE)
  if (ncol(frame) < 2L || nrow(frame) != ncol(frame) - 1L) {
    .batch_stop(row$method, ": distance Feather schema is not square: ", path)
  }
  index <- as.character(frame[[ncol(frame)]])
  column_ids <- as.character(colnames(frame)[seq_len(ncol(frame) - 1L)])
  if (anyNA(index) || any(!nzchar(trimws(index))) || anyDuplicated(index) ||
      anyDuplicated(column_ids) || !identical(column_ids, index)) {
    .batch_stop(row$method, ": distance Feather columns/index are not in identical order: ", path)
  }
  value_frame <- frame[, seq_len(ncol(frame) - 1L), drop = FALSE]
  if (!all(vapply(value_frame, is.numeric, logical(1L)))) {
    .batch_stop(row$method, ": distance Feather values are not numeric: ", path)
  }
  matrix <- suppressWarnings(as.matrix(value_frame))
  storage.mode(matrix) <- "double"
  if (anyNA(matrix) || any(!is.finite(matrix))) {
    .batch_stop(row$method, ": distance Feather contains non-finite values: ", path)
  }
  rownames(matrix) <- index
  colnames(matrix) <- index
  matrix <- .batch_validate_matrix(matrix, expected_sample_ids, "final Feather")
  list(
    method = row$method,
    path = path,
    kind = "distance_feather",
    artifact_kind = row$artifact_kind,
    bundle_key = "",
    lane = row$lane,
    matrix = matrix,
    dist_mat = stats::as.dist(matrix),
    sample_ids = rownames(matrix),
    scores = NULL
  )
}

.batch_validate_heatmap_scores <- function(scores, method, path) {
  required <- c("anosim_score", "mod_knn3_score", "cluster_score")
  if (!is.list(scores) || is.null(names(scores)) || !all(required %in% names(scores))) {
    .batch_stop(method, ": persisted scores lack required heatmap fields: ", path)
  }
  finite <- vapply(required, function(name) {
    value <- scores[[name]]
    length(value) == 1L && is.numeric(value) && is.finite(value)
  }, logical(1L))
  if (any(!finite)) .batch_stop(method, ": persisted scores contain missing/non-finite fields: ", path)
  scores
}

.batch_read_manifest_scores <- function(row, strict_checksum) {
  path <- normalizePath(row$artifact_path, mustWork = FALSE)
  if (strict_checksum) validate_batch_artifact(path, paste0(row$method, " final scores"))
  bundle <- tryCatch(
    readRDS(path),
    error = function(error) {
      .batch_stop("malformed standalone score artifact ", path, ": ", conditionMessage(error))
    }
  )
  if (!is.list(bundle) || is.null(names(bundle)) || !"scores" %in% names(bundle)) {
    .batch_stop(row$method, ": standalone score artifact lacks explicit scores key: ", path)
  }
  scores <- .batch_validate_heatmap_scores(bundle[["scores"]], row$method, path)
  list(
    method = row$method,
    path = path,
    kind = "standalone_scores",
    artifact_kind = row$artifact_kind,
    bundle_key = "scores",
    lane = row$lane,
    matrix = NULL,
    dist_mat = NULL,
    sample_ids = NULL,
    scores = scores
  )
}

load_batch_uncorrected_dataset_from_manifest <- function(
  metadata_manifest,
  artifact_manifest,
  dataset,
  registry,
  repository_root = NULL
) {
  metadata_info <- .batch_manifest_frame(metadata_manifest, "metadata", repository_root)
  artifact_info <- .batch_manifest_frame(artifact_manifest, "artifacts", repository_root)
  repository_root <- metadata_info$root
  if (!identical(repository_root, artifact_info$root)) {
    .batch_stop("metadata and artifact manifests use different repository roots")
  }
  metadata_manifest <- metadata_info$frame
  artifact_manifest <- artifact_info$frame
  .batch_validate_manifest_lane_paths(
    metadata_manifest,
    "metadata_summary_path",
    "summary_lane",
    repository_root
  )
  .batch_validate_manifest_lane_paths(
    metadata_manifest,
    "metadata_feather_path",
    "feather_lane",
    repository_root
  )
  .batch_validate_manifest_dataset_lanes(metadata_manifest, "metadata")
  .batch_validate_manifest_lane_paths(
    artifact_manifest,
    "artifact_path",
    "lane",
    repository_root
  )
  .batch_validate_manifest_dataset_lanes(artifact_manifest, "artifacts")
  metadata_rows <- metadata_manifest[metadata_manifest$dataset == dataset, , drop = FALSE]
  artifact_rows <- artifact_manifest[artifact_manifest$dataset == dataset, , drop = FALSE]
  if (nrow(metadata_rows) != 1L) .batch_stop(dataset, ": final metadata manifest must contain exactly one row")
  expected_methods <- .batch_final_method_names()
  if (nrow(artifact_rows) != length(expected_methods) ||
      !identical(artifact_rows$method, expected_methods)) {
    .batch_stop(dataset, ": final artifact manifest must contain exactly eight ordered method rows")
  }
  .batch_validate_loaded_final_composition(artifact_rows, repository_root, dataset)
  registry <- .batch_registry_for_dataset(registry, dataset)
  primary_rows <- which(as.logical(registry$is_primary))
  if (length(primary_rows) != 1L) .batch_stop(dataset, ": registry must contain exactly one primary label")
  label_col <- registry$candidate[[primary_rows[[1L]]]]
  summary_row <- metadata_rows[1L, , drop = FALSE]
  summary_path <- .batch_manifest_resolve_path(summary_row$metadata_summary_path, repository_root)
  feather_path <- .batch_manifest_resolve_path(summary_row$metadata_feather_path, repository_root)
  summary_info <- .batch_read_manifest_summary(
    summary_path,
    dataset,
    identical(summary_row$summary_lane, "final")
  )
  metadata <- .batch_read_manifest_metadata(
    feather_path,
    summary_info$sample_ids,
    label_col,
    identical(summary_row$feather_lane, "final")
  )
  if (!identical(.batch_values(metadata[[label_col]]), .batch_values(summary_info$labels))) {
    .batch_stop(dataset, ": metadata Feather labels do not match metadata summary")
  }
  methods <- vector("list", length(expected_methods))
  names(methods) <- expected_methods
  for (index in seq_along(expected_methods)) {
    row <- artifact_rows[index, , drop = FALSE]
    row$artifact_path <- .batch_manifest_resolve_path(row$artifact_path, repository_root)
    strict_checksum <- identical(row$lane, "final")
    methods[[index]] <- if (identical(row$artifact_kind, "distance_feather")) {
      .batch_read_manifest_distance_feather(row, summary_info$sample_ids, strict_checksum)
    } else if (identical(row$artifact_kind, "standalone_scores")) {
      .batch_read_manifest_scores(row, strict_checksum)
    } else {
      .batch_read_manifest_rds_bundle(
        row,
        summary_info$sample_ids,
        strict_checksum,
        require_distance = TRUE
      )
    }
  }
  null_method <- methods[["ECODA_authors_HR_NULL"]]
  if (is.null(null_method$scores)) {
    .batch_stop(dataset, ": ECODA_authors_HR_NULL lacks persisted scores")
  }
  list(
    dataset = dataset,
    metadata = metadata,
    sample_ids = summary_info$sample_ids,
    label_col = label_col,
    registry = registry,
    methods = methods,
    metadata_summary_path = summary_path,
    metadata_path = feather_path,
    metadata_summary_lane = summary_row$summary_lane,
    metadata_feather_lane = summary_row$feather_lane,
    artifact_paths = vapply(methods, function(x) x$path, character(1L)),
    artifact_lanes = vapply(methods, function(x) x$lane, character(1L))
  )
}

.batch_validity <- function(metadata, candidate, label_col = NULL) {
  if (!candidate %in% colnames(metadata)) {
    return(list(valid = FALSE, status = "MISSING", warning = paste0("missing candidate column ", candidate), values = NULL))
  }
  values <- .batch_values(metadata[[candidate]])
  valid <- !is.na(values)
  warnings <- character()
  if (!all(valid)) warnings <- c(warnings, "incomplete candidate")
  levels <- unique(values[valid])
  if (length(levels) < 2L) warnings <- c(warnings, "constant candidate")
  if (length(levels) == sum(valid) && sum(valid) == nrow(metadata)) {
    warnings <- c(warnings, "sample-unique candidate")
  }
  if (!is.null(label_col) && label_col %in% colnames(metadata)) {
    labels <- .batch_values(metadata[[label_col]])
    pair <- valid & !is.na(labels)
    if (sum(pair) > 0L) {
      tab <- table(labels[pair], values[pair])
      perfect <- nrow(tab) == ncol(tab) && all(rowSums(tab > 0) == 1L) && all(colSums(tab > 0) == 1L)
      if (perfect) warnings <- c(warnings, "perfectly confounded with biology")
    }
  }
  if (length(warnings) > 0L) {
    status <- if (any(grepl("perfectly confounded", warnings, fixed = TRUE))) "NON_ESTIMABLE" else "INVALID"
    return(list(valid = FALSE, status = status, warning = paste(unique(warnings), collapse = "; "), values = values))
  }
  list(valid = TRUE, status = "VALID", warning = "", values = values)
}

.batch_prepare_distance <- function(dist_mat, sample_ids = NULL) {
  matrix <- if (inherits(dist_mat, "dist")) as.matrix(dist_mat) else as.matrix(dist_mat)
  storage.mode(matrix) <- "double"
  ids <- rownames(matrix)
  if (is.null(ids)) ids <- colnames(matrix)
  if (is.null(ids)) ids <- as.character(seq_len(nrow(matrix)))
  if (is.null(sample_ids)) sample_ids <- ids
  matrix <- .batch_validate_matrix(matrix, as.character(sample_ids), "analysis")
  stats::as.dist(matrix)
}

.batch_complete_metadata <- function(metadata, columns) {
  keep <- rep(TRUE, nrow(metadata))
  for (column in columns) {
    if (!column %in% colnames(metadata)) return(integer())
    value <- .batch_values(metadata[[column]])
    keep <- keep & !is.na(value)
  }
  which(keep)
}

.batch_empty_metric <- function(status, warning, n_samples = 0L, candidate = NA_character_) {
  data.frame(
    candidate = candidate,
    r2 = NA_real_,
    pseudo_f = NA_real_,
    p_value = NA_real_,
    status = status,
    warning = warning,
    n_samples = as.integer(n_samples),
    stringsAsFactors = FALSE
  )
}

.batch_adonis_term <- function(
  dist_mat,
  data,
  aliases,
  term_alias,
  permutations,
  parallel = getOption("mc.cores")
) {
  distance <- dist_mat
  formula <- stats::reformulate(aliases, response = "distance")
  environment(formula) <- environment()
  warnings <- character()
  result <- tryCatch(
    withCallingHandlers(
      vegan::adonis2(
        formula,
        data = data,
        permutations = permutations,
        by = "margin",
        parallel = parallel
      ),
      warning = function(warning) {
        warnings <<- c(warnings, conditionMessage(warning))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(error) error
  )
  if (inherits(result, "error")) {
    return(list(result = NULL, warning = paste(unique(c(warnings, conditionMessage(result))), collapse = "; ")))
  }
  row <- which(rownames(result) == term_alias)
  if (length(row) != 1L) {
    return(list(result = NULL, warning = paste(unique(c(warnings, "term not returned by adonis2")), collapse = "; ")))
  }
  list(result = result[row, , drop = FALSE], warning = paste(unique(warnings), collapse = "; "))
}

compute_batch_anosim <- function(
  dist_mat,
  grouping,
  permutations = 999L,
  parallel = getOption("mc.cores")
) {
  grouping <- .batch_values(grouping)
  valid <- !is.na(grouping)
  if (sum(valid) < 3L || length(unique(grouping[valid])) < 2L) {
    return(list(statistic = NA_real_, p_value = NA_real_, status = "INVALID", warning = "ANOSIM requires at least three samples and two levels", n_samples = sum(valid)))
  }
  distance_matrix <- as.matrix(dist_mat)
  if (nrow(distance_matrix) != length(grouping) || ncol(distance_matrix) != length(grouping)) {
    .batch_stop("ANOSIM grouping length does not match distance matrix")
  }
  distance <- stats::as.dist(distance_matrix[valid, valid, drop = FALSE])
  result <- tryCatch(
    suppressWarnings(vegan::anosim(
      distance,
      grouping[valid],
      permutations = as.integer(permutations),
      parallel = parallel
    )),
    error = function(error) error
  )
  if (inherits(result, "error")) {
    return(list(statistic = NA_real_, p_value = NA_real_, status = "NON_ESTIMABLE", warning = conditionMessage(result), n_samples = sum(valid)))
  }
  list(
    statistic = as.numeric(result$statistic),
    p_value = as.numeric(result$signif),
    status = "ESTIMABLE",
    warning = "",
    n_samples = sum(valid)
  )
}

compute_batch_permanova <- function(
  dist_mat,
  metadata,
  candidate,
  biology_col = NULL,
  permutations = 999L,
  parallel = getOption("mc.cores")
) {
  if (is.null(biology_col)) {
    validity <- .batch_validity(metadata, candidate)
    model_columns <- candidate
  } else {
    if (!biology_col %in% colnames(metadata)) {
      return(.batch_empty_metric("MISSING", paste0("missing biology column ", biology_col), candidate = candidate))
    }
    validity <- .batch_validity(metadata, candidate, biology_col)
    model_columns <- c(biology_col, candidate)
  }
  if (!isTRUE(validity$valid)) {
    return(.batch_empty_metric(validity$status, validity$warning, candidate = candidate))
  }
  complete <- .batch_complete_metadata(metadata, model_columns)
  if (length(complete) < 3L) {
    return(.batch_empty_metric("INVALID", "fewer than three complete-case samples", candidate = candidate))
  }
  data <- data.frame(row.names = rownames(metadata)[complete], stringsAsFactors = FALSE)
  aliases <- character()
  for (index in seq_along(model_columns)) {
    alias <- paste0("batch_model_", index)
    data[[alias]] <- factor(.batch_values(metadata[[model_columns[[index]]]])[complete])
    aliases <- c(aliases, alias)
  }
  if (any(vapply(data, function(x) nlevels(x) < 2L, logical(1)))) {
    return(.batch_empty_metric("INVALID", "complete-case model contains a constant term", length(complete), candidate))
  }
  distance_matrix <- as.matrix(if (inherits(dist_mat, "dist")) dist_mat else dist_mat)
  distance_matrix <- distance_matrix[complete, complete, drop = FALSE]
  distance <- stats::as.dist(distance_matrix)
  term_alias <- aliases[[length(aliases)]]
  adonis <- .batch_adonis_term(distance, data, aliases, term_alias, permutations, parallel)
  if (is.null(adonis$result)) {
    return(.batch_empty_metric("NON_ESTIMABLE", adonis$warning, length(complete), candidate))
  }
  row <- adonis$result
  data.frame(
    candidate = candidate,
    r2 = as.numeric(row$R2[[1L]]),
    pseudo_f = as.numeric(row$F[[1L]]),
    p_value = as.numeric(row$`Pr(>F)`[[1L]]),
    status = "ESTIMABLE",
    warning = adonis$warning,
    n_samples = as.integer(length(complete)),
    stringsAsFactors = FALSE
  )
}

batch_joint_nested_rules <- function(dataset) {
  rules <- list()
  if (identical(dataset, "Lung")) {
    rules[["origin_fine"]] <- list(
      keep = "origin",
      reason = "origin_fine is a documented finer-grained origin field; retain origin"
    )
  }
  if (identical(dataset, "Kidney_KPMP")) {
    rules[["condition.l2"]] <- list(
      keep = "condition.l1",
      reason = "condition.l2 is finer-grained than condition.l1; retain condition.l1"
    )
    rules[["condition.long"]] <- list(
      keep = "condition.l1",
      reason = "condition.long is finer-grained than condition.l1; retain condition.l1"
    )
  }
  rules
}

.batch_partition_equivalent <- function(left, right) {
  left <- .batch_values(left)
  right <- .batch_values(right)
  if (length(left) != length(right)) return(FALSE)
  keep <- !is.na(left) & !is.na(right)
  if (!any(keep) || any(is.na(left)) || any(is.na(right))) return(FALSE)
  identical(
    outer(left[keep], left[keep], "=="),
    outer(right[keep], right[keep], "==")
  )
}

.batch_joint_model_class <- function(registry, source_indices) {
  classes <- unique(registry$candidate_class[source_indices])
  if (length(classes) == 1L) classes else "shared_biological_technical"
}

.batch_joint_composite_values <- function(metadata, candidates) {
  values <- lapply(candidates, function(candidate) .batch_values(metadata[[candidate]]))
  Reduce(function(left, right) paste(left, right, sep = "__"), values)
}

.batch_joint_model_info <- function(metadata, entries, active) {
  if (length(active) == 0L) return(NULL)
  complete <- rep(TRUE, nrow(metadata))
  for (entry_index in active) {
    values <- entries[[entry_index]]$values
    complete <- complete & !is.na(values)
  }
  complete_rows <- which(complete)
  if (length(complete_rows) < 3L) return(NULL)
  aliases <- paste0("joint_term_", seq_along(active))
  data <- data.frame(
    row.names = rownames(metadata)[complete_rows],
    stringsAsFactors = FALSE
  )
  for (index in seq_along(active)) {
    data[[aliases[[index]]]] <- factor(entries[[active[[index]]] ]$values[complete_rows])
  }
  formula <- stats::reformulate(aliases)
  model_matrix <- tryCatch(
    stats::model.matrix(formula, data = data),
    error = function(error) error
  )
  if (inherits(model_matrix, "error")) {
    return(list(error = model_matrix, complete = complete_rows, data = data, aliases = aliases))
  }
  assignment <- attr(model_matrix, "assign")
  rank_full <- qr(model_matrix)$rank
  term_estimable <- vapply(seq_along(aliases), function(index) {
    columns <- which(assignment == index)
    if (length(columns) == 0L) return(FALSE)
    rank_without <- qr(
      model_matrix[, setdiff(seq_len(ncol(model_matrix)), columns), drop = FALSE]
    )$rank
    rank_full - rank_without == length(columns)
  }, logical(1))
  list(
    error = NULL,
    complete = complete_rows,
    data = data,
    aliases = aliases,
    formula = formula,
    model_matrix = model_matrix,
    rank = rank_full,
    term_estimable = term_estimable
  )
}

prepare_batch_joint_design <- function(
  metadata,
  candidate_registry,
  near_unique_fraction = 0.50
) {
  registry <- .batch_registry_for_dataset(candidate_registry)
  if (length(near_unique_fraction) != 1L ||
      !is.finite(near_unique_fraction) ||
      near_unique_fraction <= 0 ||
      near_unique_fraction >= 1) {
    .batch_stop("near_unique_fraction must be one finite value in (0, 1)")
  }
  dataset <- if ("dataset" %in% colnames(registry)) registry$dataset[[1L]] else ""
  primary_row <- which(registry$is_primary)
  if (length(primary_row) != 1L) {
    .batch_stop("registry must contain exactly one primary biology column")
  }
  primary <- registry$candidate[[primary_row]]
  rows <- data.frame(
    candidate = registry$candidate,
    candidate_class = registry$candidate_class,
    is_primary = as.logical(registry$is_primary),
    formula_alias = registry$formula_alias,
    status = NA_character_,
    warning = NA_character_,
    joint_status = NA_character_,
    joint_warning = NA_character_,
    joint_model_term = NA_character_,
    joint_model_class = NA_character_,
    joint_reduction_group = NA_character_,
    n_samples = as.integer(nrow(metadata)),
    n_levels = integer(nrow(registry)),
    near_unique_fraction = NA_real_,
    stringsAsFactors = FALSE
  )
  validities <- vector("list", nrow(registry))
  for (index in seq_len(nrow(registry))) {
    candidate <- registry$candidate[[index]]
    validities[[index]] <- if (isTRUE(registry$is_primary[[index]])) {
      .batch_validity(metadata, candidate)
    } else {
      .batch_validity(metadata, candidate, primary)
    }
    values <- if (candidate %in% colnames(metadata)) .batch_values(metadata[[candidate]]) else character()
    rows$n_levels[[index]] <- length(unique(values[!is.na(values)]))
    rows$near_unique_fraction[[index]] <- if (nrow(metadata) > 0L) {
      rows$n_levels[[index]] / nrow(metadata)
    } else {
      NA_real_
    }
    rows$status[[index]] <- validities[[index]]$status
    rows$warning[[index]] <- validities[[index]]$warning
  }

  processing_order <- c(
    primary_row,
    which(!registry$is_primary & registry$candidate_class == "technical"),
    which(!registry$is_primary & registry$candidate_class != "technical")
  )
  entries <- list()
  nested_rules <- batch_joint_nested_rules(dataset)
  for (index in processing_order) {
    candidate <- registry$candidate[[index]]
    validity <- validities[[index]]
    values <- if (candidate %in% colnames(metadata)) .batch_values(metadata[[candidate]]) else character()
    if (!isTRUE(validity$valid) && !isTRUE(registry$is_primary[[index]])) {
      if (identical(validity$status, "NON_ESTIMABLE") &&
          grepl("perfectly confounded", validity$warning, fixed = TRUE)) {
        rows$joint_status[[index]] <- "DROPPED_CONFOUNDED_PRIMARY"
        rows$joint_warning[[index]] <- "candidate is perfectly confounded with primary biology"
      } else {
        rows$joint_status[[index]] <- "DROPPED_INVALID"
        rows$joint_warning[[index]] <- validity$warning
      }
      rows$status[[index]] <- rows$joint_status[[index]]
      next
    }
    if (!isTRUE(validity$valid) && isTRUE(registry$is_primary[[index]])) {
      rows$joint_status[[index]] <- "INVALID_PRIMARY"
      rows$joint_warning[[index]] <- validity$warning
      rows$status[[index]] <- rows$joint_status[[index]]
      next
    }
    if (!isTRUE(registry$is_primary[[index]]) &&
        rows$n_levels[[index]] / nrow(metadata) > near_unique_fraction) {
      rows$joint_status[[index]] <- "DROPPED_NEAR_UNIQUE"
      rows$joint_warning[[index]] <- paste0(
        "near-unique candidate: ", rows$n_levels[[index]], "/", nrow(metadata),
        " levels (threshold ", format(near_unique_fraction, trim = TRUE), ")"
      )
      rows$status[[index]] <- rows$joint_status[[index]]
      next
    }
    nested <- nested_rules[[candidate]]
    if (!is.null(nested) && any(vapply(
      entries,
      function(entry) nested$keep %in% entry$source_candidates,
      logical(1)
    ))) {
      rows$joint_status[[index]] <- "DROPPED_NESTED"
      rows$joint_warning[[index]] <- nested$reason
      rows$status[[index]] <- rows$joint_status[[index]]
      next
    }
    matching <- which(vapply(
      entries,
      function(entry) .batch_partition_equivalent(values, entry$partition_reference),
      logical(1)
    ))
    if (length(matching) > 0L) {
      entry_index <- matching[[1L]]
      entry <- entries[[entry_index]]
      if (isTRUE(entry$is_primary)) {
        rows$joint_status[[index]] <- "DROPPED_DUPLICATE_PRIMARY"
        rows$joint_warning[[index]] <- paste0(
          "exact metadata partition already represented by primary biology '",
          entry$term, "'"
        )
        rows$status[[index]] <- rows$joint_status[[index]]
        next
      }
      source_indices <- c(entry$source_indices, index)
      source_candidates <- c(entry$source_candidates, candidate)
      composite_term <- paste(source_candidates, collapse = "__")
      entry$source_indices <- source_indices
      entry$source_candidates <- source_candidates
      entry$term <- composite_term
      entry$values <- .batch_joint_composite_values(metadata, source_candidates)
      entry$class <- .batch_joint_model_class(registry, source_indices)
      entries[[entry_index]] <- entry
      rows$joint_status[source_indices] <- c(
        "RETAINED_COMPOSITE",
        rep("MERGED_EXACT_PARTITION", length(source_indices) - 1L)
      )
      rows$joint_warning[source_indices] <- paste0(
        "exact metadata partition merged as ", composite_term,
        "; original fields are not modeled separately"
      )
      rows$joint_model_term[source_indices] <- composite_term
      rows$joint_model_class[source_indices] <- entry$class
      rows$joint_reduction_group[source_indices] <- composite_term
      rows$status[source_indices] <- rows$joint_status[source_indices]
      next
    }
    entry_index <- length(entries) + 1L
    entries[[entry_index]] <- list(
      source_indices = index,
      source_candidates = candidate,
      term = candidate,
      values = values,
      partition_reference = values,
      class = registry$candidate_class[[index]],
      is_primary = isTRUE(registry$is_primary[[index]])
    )
    rows$joint_status[[index]] <- "RETAINED"
    rows$joint_model_term[[index]] <- candidate
    rows$joint_model_class[[index]] <- registry$candidate_class[[index]]
    rows$joint_reduction_group[[index]] <- candidate
    rows$status[[index]] <- rows$joint_status[[index]]
  }

  primary_entry <- which(vapply(entries, function(entry) isTRUE(entry$is_primary), logical(1)))
  if (length(primary_entry) != 1L) {
    rows$joint_design_status <- "UNAVAILABLE"
    rows$joint_design_warning <- "primary biology is not estimable"
    return(list(
      rows = rows,
      entries = entries,
      active = integer(),
      model_info = NULL,
      status = "UNAVAILABLE",
      warning = rows$joint_design_warning[[1L]],
      n_samples = 0L,
      reduced = TRUE
    ))
  }

  active <- seq_along(entries)
  repeat {
    info <- .batch_joint_model_info(metadata, entries, active)
    if (is.null(info)) break
    if (is.null(info$error) && all(info$term_estimable)) break
    if (is.null(info$error)) {
      bad <- which(!info$term_estimable)
    } else {
      bad <- seq_along(active)
    }
    bad <- bad[!vapply(active[bad], function(entry_index) isTRUE(entries[[entry_index]]$is_primary), logical(1))]
    if (length(bad) == 0L) break
    # Preserve the authoritative registry order (primary, technical, then
    # secondary biology). When an unrelated term is algebraically aliased,
    # drop the latest retained term rather than claiming semantic nesting.
    drop_position <- bad[[length(bad)]]
    drop_entry_index <- active[[drop_position]]
    entry <- entries[[drop_entry_index]]
    retained_terms <- vapply(active[active != drop_entry_index], function(entry_index) entries[[entry_index]]$term, character(1))
    warning_text <- paste0(
      "dropped from reduced joint model because it was aliased/rank-deficient; ",
      "retained terms: ", paste(retained_terms, collapse = ", ")
    )
    rows$joint_status[entry$source_indices] <- "DROPPED_ALIASED"
    rows$status[entry$source_indices] <- rows$joint_status[entry$source_indices]
    rows$joint_warning[entry$source_indices] <- warning_text
    active <- active[active != drop_entry_index]
  }
  info <- .batch_joint_model_info(metadata, entries, active)
  if (is.null(info) || is.null(info$error) == FALSE || any(!info$term_estimable)) {
    rows$joint_design_status <- "NON_ESTIMABLE"
    rows$joint_design_warning <- "reduced joint design remains rank-deficient after deterministic reductions"
    return(list(
      rows = rows,
      entries = entries,
      active = active,
      model_info = info,
      status = "NON_ESTIMABLE",
      warning = rows$joint_design_warning[[1L]],
      n_samples = if (is.null(info)) 0L else length(info$complete),
      reduced = TRUE
    ))
  }
  for (entry_index in active) {
    entry <- entries[[entry_index]]
    rows$joint_model_term[entry$source_indices] <- entry$term
    rows$joint_model_class[entry$source_indices] <- entry$class
    rows$joint_reduction_group[entry$source_indices] <- entry$term
  }
  reduced <- any(!rows$joint_status %in% c("RETAINED", "RETAINED_COMPOSITE"))
  design_status <- if (reduced) "ESTIMABLE_REDUCED" else "ESTIMABLE"
  design_warning <- .batch_join_warnings(rows$joint_warning)
  rows$joint_design_status <- design_status
  rows$joint_design_warning <- design_warning
  list(
    rows = rows,
    entries = entries,
    active = active,
    model_info = info,
    status = design_status,
    warning = design_warning,
    n_samples = length(info$complete),
    reduced = reduced
  )
}
.batch_joint_design <- function(
  dist_mat,
  metadata,
  registry,
  permutations = 999L,
  parallel = getOption("mc.cores")
) {
  reduction <- prepare_batch_joint_design(metadata, registry)
  status_table <- reduction$rows
  if (identical(reduction$status, "UNAVAILABLE")) {
    return(list(
      rows = status_table,
      decomposition = NULL,
      status = reduction$status,
      warning = reduction$warning,
      n_samples = reduction$n_samples,
      full_model_r2 = NA_real_
    ))
  }
  if (identical(reduction$status, "NON_ESTIMABLE")) {
    return(list(
      rows = status_table,
      decomposition = NULL,
      status = reduction$status,
      warning = reduction$warning,
      n_samples = reduction$n_samples,
      full_model_r2 = NA_real_
    ))
  }
  info <- reduction$model_info
  active <- reduction$active
  distance_matrix <- as.matrix(if (inherits(dist_mat, "dist")) dist_mat else dist_mat)
  distance <- stats::as.dist(distance_matrix[info$complete, info$complete, drop = FALSE])
  term_formula <- stats::reformulate(info$aliases, response = "distance")
  environment(term_formula) <- environment()
  warnings <- character()
  full_model <- tryCatch(
    withCallingHandlers(
      vegan::adonis2(
        term_formula,
        data = info$data,
        permutations = as.integer(permutations),
        parallel = parallel
      ),
      warning = function(warning) {
        warnings <<- c(warnings, conditionMessage(warning))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(error) error
  )
  marginal_model <- tryCatch(
    withCallingHandlers(
      vegan::adonis2(
        term_formula,
        data = info$data,
        permutations = as.integer(permutations),
        by = "margin",
        parallel = parallel
      ),
      warning = function(warning) {
        warnings <<- c(warnings, conditionMessage(warning))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(error) error
  )
  if (inherits(full_model, "error") || inherits(marginal_model, "error")) {
    error <- if (inherits(full_model, "error")) full_model else marginal_model
    status_table$status <- "NON_ESTIMABLE"
    status_table$joint_status <- "NON_ESTIMABLE"
    status_table$warning <- .batch_join_warnings(status_table$warning, conditionMessage(error))
    return(list(
      rows = status_table,
      decomposition = NULL,
      status = "NON_ESTIMABLE",
      warning = conditionMessage(error),
      n_samples = length(info$complete),
      full_model_r2 = NA_real_
    ))
  }

  full_model_r2 <- as.numeric(full_model$R2[[1L]])
  status_table$r2 <- NA_real_
  status_table$pseudo_f <- NA_real_
  status_table$p_value <- NA_real_
  status_table$p_adjusted_holm <- NA_real_
  for (index in seq_along(active)) {
    entry <- reduction$entries[[active[[index]]]]
    source_row <- entry$source_indices[[1L]]
    result_row <- which(rownames(marginal_model) == info$aliases[[index]])
    if (length(result_row) != 1L || !is.finite(marginal_model$R2[[result_row]])) {
      status_table$status[entry$source_indices] <- "NON_ESTIMABLE"
      status_table$joint_status[entry$source_indices] <- "NON_ESTIMABLE"
      status_table$joint_warning[entry$source_indices] <- "term was not returned by adonis2"
      next
    }
    status_table$status[[source_row]] <- "ESTIMABLE"
    status_table$r2[[source_row]] <- as.numeric(marginal_model$R2[[result_row]])
    status_table$pseudo_f[[source_row]] <- as.numeric(marginal_model$F[[result_row]])
    status_table$p_value[[source_row]] <- as.numeric(marginal_model$`Pr(>F)`[[result_row]])
  }
  status_table$n_samples <- as.integer(length(info$complete))
  status_table$full_model_r2 <- full_model_r2
  adjusted <- status_table$status == "ESTIMABLE" & is.finite(status_table$p_value)
  if (any(adjusted)) {
    status_table$p_adjusted_holm[adjusted] <- stats::p.adjust(
      status_table$p_value[adjusted],
      method = "holm"
    )
  }
  status_table$warning <- mapply(
    .batch_join_warnings,
    status_table$warning,
    status_table$joint_warning,
    SIMPLIFY = TRUE,
    USE.NAMES = FALSE
  )
  status_table$warning[is.na(status_table$warning)] <- ""
  term_r2 <- vapply(active, function(entry_index) {
    source_row <- reduction$entries[[entry_index]]$source_indices[[1L]]
    status_table$r2[[source_row]]
  }, numeric(1))
  term_classes <- vapply(active, function(entry_index) reduction$entries[[entry_index]]$class, character(1))
  unique_biological <- sum(term_r2[term_classes %in% c("biological_primary", "biological_secondary")], na.rm = TRUE)
  unique_technical <- sum(term_r2[term_classes == "technical"], na.rm = TRUE)
  shared <- max(0, full_model_r2 - unique_biological - unique_technical)
  residual <- max(0, 1 - full_model_r2)
  component_warning <- .batch_join_warnings(reduction$warning, paste(warnings, collapse = "; "))
  components <- data.frame(
    component = c("Unique Biological", "Unique Technical", "Shared / Confounded", "Residual / Unexplained"),
    r2 = c(unique_biological, unique_technical, shared, residual),
    status = reduction$status,
    warning = component_warning,
    n_samples = as.integer(length(info$complete)),
    full_model_r2 = full_model_r2,
    stringsAsFactors = FALSE
  )
  status_table$joint_design_warning <- component_warning
  list(
    rows = status_table,
    decomposition = components,
    status = reduction$status,
    warning = component_warning,
    n_samples = length(info$complete),
    full_model_r2 = full_model_r2
  )
}

compute_batch_joint_permanova <- function(
  dist_mat,
  metadata,
  candidate_registry,
  permutations = 999L,
  parallel = getOption("mc.cores")
) {
  .batch_joint_design(dist_mat, metadata, candidate_registry, permutations, parallel)
}

compute_batch_nmi <- function(metadata, candidate_registry) {
  registry <- .batch_registry_for_dataset(candidate_registry)
  candidates <- registry$candidate
  matrix <- matrix(NA_real_, nrow = length(candidates), ncol = length(candidates), dimnames = list(candidates, candidates))
  .nmi <- function(x, y) {
    x <- .batch_values(x); y <- .batch_values(y)
    keep <- !is.na(x) & !is.na(y)
    x <- x[keep]; y <- y[keep]
    if (length(x) == 0L || length(unique(x)) < 2L || length(unique(y)) < 2L) return(NA_real_)
    table_xy <- table(x, y)
    pxy <- table_xy / sum(table_xy)
    px <- rowSums(pxy); py <- colSums(pxy)
    nonzero <- pxy > 0
    mutual_information <- sum(pxy[nonzero] * log(pxy[nonzero] / outer(px, py)[nonzero]))
    entropy_x <- -sum(px[px > 0] * log(px[px > 0]))
    entropy_y <- -sum(py[py > 0] * log(py[py > 0]))
    if (entropy_x <= 0 || entropy_y <= 0) return(NA_real_)
    max(0, min(1, mutual_information / sqrt(entropy_x * entropy_y)))
  }
  for (i in seq_along(candidates)) {
    if (candidates[[i]] %in% colnames(metadata)) matrix[i, i] <- 1
    if (i < length(candidates)) {
      for (j in seq.int(i + 1L, length(candidates))) {
        score <- if (candidates[[i]] %in% colnames(metadata) && candidates[[j]] %in% colnames(metadata)) {
          .nmi(metadata[[candidates[[i]]]], metadata[[candidates[[j]]]])
        } else {
          NA_real_
        }
        matrix[i, j] <- score
        matrix[j, i] <- score
      }
    }
  }
  matrix
}

plot_batch_nmi_heatmap <- function(nmi_matrix, dataset = "", threshold = 0.70) {
  if (!is.matrix(nmi_matrix) || nrow(nmi_matrix) != ncol(nmi_matrix)) .batch_stop("NMI heatmap requires a square matrix")
  ordered <- rownames(nmi_matrix)
  if (is.null(ordered) || !identical(ordered, colnames(nmi_matrix))) .batch_stop("NMI matrix row/column labels differ")
  frame <- expand.grid(row = ordered, column = ordered, stringsAsFactors = FALSE)
  frame$nmi <- as.vector(nmi_matrix[cbind(match(frame$row, ordered), match(frame$column, ordered))])
  frame$label <- ifelse(is.na(frame$nmi), "NA", sprintf("%.2f", frame$nmi))
  frame$severe <- !is.na(frame$nmi) & frame$nmi > threshold
  ggplot2::ggplot(frame, ggplot2::aes(x = column, y = row, fill = nmi)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.2, na.rm = FALSE) +
    ggplot2::geom_text(ggplot2::aes(label = label), size = 2.5, na.rm = FALSE) +
    ggplot2::scale_fill_gradient(
      low = "white", high = "#B2182B", limits = c(0, 1), na.value = "grey80",
      name = "NMI"
    ) +
    ggplot2::scale_x_discrete(limits = ordered, drop = FALSE) +
    ggplot2::scale_y_discrete(limits = rev(ordered), drop = FALSE) +
    ggplot2::labs(
      title = paste0(dataset, " metadata NMI"),
      subtitle = paste0("Metadata-only; NMI > ", format(threshold, nsmall = 2), " indicates severe collinearity"),
      x = NULL,
      y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), panel.grid = ggplot2::element_blank())
}

make_batch_metric_table <- function(
  dataset,
  method,
  metadata,
  candidate_registry,
  dist_mat,
  artifact_path,
  permutations = 999L,
  parallel = getOption("mc.cores"),
  permanova_permutations = permutations,
  precomputed_anosim = NULL
) {
  registry <- .batch_registry_for_dataset(candidate_registry, dataset)
  primary <- registry$candidate[registry$is_primary][[1L]]
  rows <- lapply(seq_len(nrow(registry)), function(index) {
    candidate <- registry$candidate[[index]]
    cached_primary_anosim <- identical(candidate, primary) &&
      length(precomputed_anosim) == 1L &&
      is.finite(precomputed_anosim)
    anosim <- if (cached_primary_anosim) {
      list(
        statistic = as.numeric(precomputed_anosim),
        p_value = NA_real_,
        status = "ESTIMABLE",
        warning = "primary ANOSIM statistic reused from persisted/cached heatmap metric; permutation p-value not persisted",
        n_samples = nrow(metadata)
      )
    } else if (candidate %in% colnames(metadata)) {
      compute_batch_anosim(dist_mat, metadata[[candidate]], permutations, parallel)
    } else {
      list(statistic = NA_real_, p_value = NA_real_, status = "MISSING", warning = paste0("missing candidate column ", candidate), n_samples = 0L)
    }
    univariate <- compute_batch_permanova(dist_mat, metadata, candidate, NULL, permanova_permutations, parallel)
    informed <- if (identical(candidate, primary)) {
      .batch_empty_metric("NOT_A_CANDIDATE", "primary biology omitted from biology-informed candidate panel", candidate = candidate)
    } else {
      compute_batch_permanova(dist_mat, metadata, candidate, primary, permanova_permutations, parallel)
    }
    data.frame(
      dataset = dataset,
      method = method,
      method_label = if (exists("method_label_map_main", inherits = TRUE) && method %in% names(method_label_map_main)) unname(method_label_map_main[[method]]) else method,
      candidate = candidate,
      candidate_class = registry$candidate_class[[index]],
      is_primary = isTRUE(registry$is_primary[[index]]),
      sample_count = nrow(metadata),
      anosim_statistic = anosim$statistic,
      anosim_p_value = anosim$p_value,
      anosim_status = anosim$status,
      anosim_warning = anosim$warning,
      univariate_r2 = univariate$r2,
      univariate_pseudo_f = univariate$pseudo_f,
      univariate_p_value = univariate$p_value,
      univariate_status = univariate$status,
      univariate_warning = univariate$warning,
      biology_informed_r2 = informed$r2,
      biology_informed_pseudo_f = informed$pseudo_f,
      biology_informed_p_value = informed$p_value,
      biology_informed_status = informed$status,
      biology_informed_warning = informed$warning,
      artifact_path = artifact_path,
      warning = .batch_join_warnings(anosim$warning, univariate$warning, informed$warning),
      stringsAsFactors = FALSE
    )
  })
  result <- do.call(rbind, rows)
  result$biology_informed_p_adjusted_holm <- NA_real_
  valid_univariate <- result$univariate_status == "ESTIMABLE" & is.finite(result$univariate_p_value)
  valid_informed <- result$biology_informed_status == "ESTIMABLE" & is.finite(result$biology_informed_p_value)
  if (any(valid_univariate)) result$univariate_p_adjusted_holm[valid_univariate] <- stats::p.adjust(result$univariate_p_value[valid_univariate], "holm")
  if (any(valid_informed)) result$biology_informed_p_adjusted_holm[valid_informed] <- stats::p.adjust(result$biology_informed_p_value[valid_informed], "holm")
  result
}

make_batch_joint_table <- function(dataset, method, joint_result, artifact_path) {
  rows <- joint_result$rows
  numeric_columns <- c(
    "r2", "pseudo_f", "p_value", "p_adjusted_holm", "n_samples",
    "full_model_r2"
  )
  for (column in numeric_columns) {
    if (!column %in% colnames(rows)) rows[[column]] <- NA_real_
  }
  character_columns <- c(
    "joint_status", "joint_warning", "joint_model_term",
    "joint_model_class", "joint_reduction_group",
    "joint_design_status", "joint_design_warning"
  )
  for (column in character_columns) {
    if (!column %in% colnames(rows)) rows[[column]] <- NA_character_
  }
  rows$dataset <- dataset
  rows$method <- method
  rows$method_label <- if (exists("method_label_map_main", inherits = TRUE) && method %in% names(method_label_map_main)) unname(method_label_map_main[[method]]) else method
  rows$sample_count <- as.integer(joint_result$n_samples)
  rows$full_model_r2 <- ifelse(
    is.finite(rows$full_model_r2),
    rows$full_model_r2,
    as.numeric(joint_result$full_model_r2)
  )
  rows$reduction_status <- rows$joint_status
  rows$reduction_warning <- rows$joint_warning
  rows$joint_design_status <- ifelse(
    nzchar(rows$joint_design_status),
    rows$joint_design_status,
    as.character(joint_result$status)
  )
  rows$joint_design_warning <- ifelse(
    nzchar(rows$joint_design_warning),
    rows$joint_design_warning,
    as.character(joint_result$warning)
  )
  rows$artifact_path <- artifact_path
  rows
}

make_batch_nmi_table <- function(dataset, nmi_matrix, candidate_registry) {
  registry <- .batch_registry_for_dataset(candidate_registry)
  ordered <- registry$candidate
  pairs <- list()
  row_index <- 0L
  for (i in seq_along(ordered)) {
    for (j in seq_along(ordered)) {
      row_index <- row_index + 1L
      score <- nmi_matrix[ordered[[i]], ordered[[j]]]
      pairs[[row_index]] <- data.frame(
        dataset = dataset,
        candidate_a = ordered[[i]],
        candidate_b = ordered[[j]],
        candidate_a_class = registry$candidate_class[[i]],
        candidate_b_class = registry$candidate_class[[j]],
        nmi = as.numeric(score),
        severe_collinearity = !identical(ordered[[i]], ordered[[j]]) &&
          !is.na(score) && score > 0.70,
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(pairs) == 0L) return(data.frame())
  do.call(rbind, pairs)
}
write_batch_analysis_table <- function(data, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path <- normalizePath(path, mustWork = FALSE)
  tmp <- paste0(path, ".tmp.", Sys.getpid(), ".", as.integer(stats::runif(1, 1, 1e9)))
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  utils::write.csv(data, tmp, row.names = FALSE, na = "")
  if (!file.exists(tmp) || file.info(tmp)$size <= 0) .batch_stop("empty analysis table temporary file: ", tmp)
  if (!file.rename(tmp, path)) {
    if (file.exists(path)) unlink(path)
    if (!file.rename(tmp, path)) .batch_stop("could not atomically install analysis table: ", path)
  }
  .batch_write_checksum(path)
  validate_batch_artifact(path, "analysis table")
  invisible(path)
}

.batch_mds_scores <- function(dist_mat, grouping) {
  values <- .batch_values(grouping)
  keep <- !is.na(values)
  n_groups <- length(unique(values[keep]))
  if (sum(keep) < 3L || n_groups < 2L || n_groups >= sum(keep)) {
    return(rep(NA_real_, 3L))
  }
  distance <- if (all(keep)) dist_mat else stats::as.dist(as.matrix(dist_mat)[keep, keep])
  labels <- factor(values[keep])
  c(
    compute_batch_anosim(distance, labels, permutations = 0L, parallel = 1L)$statistic,
    clust_eval(distance, labels),
    calc_modularity(distance, labels, 3)
  )
}

plot_batch_mds_panels <- function(dataset_result, batch_cols, method_labels) {
  selected_methods <- names(method_labels)
  dataset <- dataset_result$dataset
  batch_cols <- as.character(unlist(batch_cols, use.names = FALSE))
  if (length(batch_cols) == 0L || anyNA(batch_cols) || any(!nzchar(batch_cols))) {
    stop(dataset, ": no configured batch columns")
  }
  missing_cols <- setdiff(batch_cols, colnames(dataset_result$metadata))
  if (length(missing_cols) > 0L) {
    stop(dataset, ": metadata lacks configured batch columns: ", paste(missing_cols, collapse = ", "))
  }
  batch_values <- lapply(batch_cols, function(column) {
    .batch_values(dataset_result$metadata[[column]])
  })
  batch_labels <- lapply(batch_values, factor, exclude = NULL)
  names(batch_labels) <- paste0("batch_", batch_cols)
  batch_titles <- paste0("Batch: ", batch_cols)
  if (length(batch_cols) > 1L) {
    combined <- do.call(paste, c(batch_values, list(sep = " | ")))
    combined[!Reduce(`&`, lapply(batch_values, function(x) !is.na(x)))] <- NA_character_
    batch_labels$batch_combined <- factor(combined, exclude = NULL)
    batch_titles <- c(batch_titles, paste0("Batch: ", paste(batch_cols, collapse = " + ")))
  }
  groupings <- c(
    list(biological = factor(dataset_result$metadata[[dataset_result$label_col]])),
    batch_labels
  )
  grouping_titles <- c(paste0("Biology: ", dataset_result$label_col), batch_titles)
  base_plots <- lapply(selected_methods, function(method) {
    plot_mds(
      dataset_result$methods[[method]]$dist_mat,
      groupings[[1L]],
      title = unname(method_labels[[method]]),
      cluster_score = FALSE,
      mod_score = FALSE,
      sil_score = FALSE,
      anosim_score = FALSE
    ) + ggplot2::aes(shape = NULL)
  })
  panels <- lapply(seq_along(groupings), function(index) {
    plots <- lapply(seq_along(selected_methods), function(method_index) {
      plot <- base_plots[[method_index]]
      method_result <- dataset_result$methods[[selected_methods[[method_index]]]]
      plot$data$Cluster <- groupings[[index]]
      scores <- if (index == 1L && !is.null(method_result$scores)) {
        as.numeric(unlist(method_result$scores[c("anosim_score", "cluster_score", "mod_knn3_score")]))
      } else {
        .batch_mds_scores(method_result$dist_mat, groupings[[index]])
      }
      plot +
        ggplot2::labs(
          subtitle = sprintf("ANOSIM: %.3f\nSeparation score: %.3f", scores[[1L]], mean(scores)),
          color = if (index == 1L) "Biology" else "Batch"
        ) +
        ggplot2::guides(color = ggplot2::guide_legend(ncol = 2, byrow = TRUE))
    })
    (patchwork::wrap_plots(plots, ncol = 2, guides = "collect") +
      patchwork::plot_annotation(title = dataset, subtitle = grouping_titles[[index]])) &
      ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 8))
  })
  names(panels) <- names(groupings)
  panels
}

plot_batch_mds_comparison <- function(uncorrected, corrected, batch_cols, method_labels) {
  dataset <- uncorrected$dataset
  if (length(dataset) != 1L || is.na(dataset) || !nzchar(trimws(dataset)) ||
      !identical(dataset, corrected$dataset)) {
    .batch_stop("MDS comparison requires the same nonempty dataset identity in both lanes")
  }
  sample_ids <- lapply(list(uncorrected, corrected), function(result) {
    samples <- as.character(result$metadata[["Sample"]])
    if (length(samples) == 0L || anyNA(samples) ||
        any(!nzchar(trimws(samples))) || anyDuplicated(samples)) {
      .batch_stop(dataset, ": MDS comparison requires unique nonempty metadata$Sample values in both lanes")
    }
    samples
  })
  if (!identical(sample_ids[[1L]], sample_ids[[2L]])) {
    .batch_stop(dataset, ": MDS comparison metadata$Sample membership/order mismatch")
  }
  left_panels <- plot_batch_mds_panels(uncorrected, batch_cols, method_labels)
  right_panels <- plot_batch_mds_panels(corrected, batch_cols, method_labels)
  panels <- lapply(names(left_panels), function(name) {
    paired <- lapply(seq_along(method_labels), function(index) {
      left <- left_panels[[name]][[index]]
      right <- right_panels[[name]][[index]]
      # Explicit shared limits preserve label colours even if one lane lacks a group.
      group_levels <- unique(c(levels(left$data$Cluster), levels(right$data$Cluster)))
      list(
        left +
          ggplot2::labs(title = paste0(method_labels[[index]], "\nUncorrected (n = ", nrow(left$data), ")")) +
          ggplot2::scale_color_discrete(limits = group_levels, drop = FALSE),
        right +
          ggplot2::labs(title = paste0(method_labels[[index]], "\nCorrected (n = ", nrow(right$data), ")")) +
          ggplot2::scale_color_discrete(limits = group_levels, drop = FALSE)
      )
    })
    grouping_title <- if (name == "biological") {
      paste0("Biology: ", corrected$label_col)
    } else if (name == "batch_combined") {
      paste0("Batch: ", paste(unlist(batch_cols, use.names = FALSE), collapse = " + "))
    } else {
      paste0("Batch: ", substring(name, nchar("batch_") + 1L))
    }
    (patchwork::wrap_plots(do.call(c, paired), ncol = 2, guides = "collect") +
      patchwork::plot_annotation(title = corrected$dataset, subtitle = grouping_title)) &
      ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 8))
  })
  names(panels) <- names(left_panels)
  panels
}

batch_biology_tables <- function(metadata, label_col, batch_cols) {
  batch_cols <- as.character(unlist(batch_cols, use.names = FALSE))
  required <- c("Sample", label_col, batch_cols)
  if (length(label_col) != 1L || length(batch_cols) == 0L ||
      anyNA(required) || any(!nzchar(required)) ||
      !all(required %in% names(metadata))) {
    .batch_stop("bio/batch tables require Sample and all configured label/batch columns")
  }
  sample_ids <- .batch_values(metadata$Sample)
  if (length(sample_ids) == 0L || anyNA(sample_ids) || anyDuplicated(sample_ids)) {
    .batch_stop("bio/batch tables require one row per unique nonempty Sample")
  }
  display_values <- function(values) {
    values <- .batch_values(values)
    values[is.na(values)] <- "<NA>"
    values
  }
  biology <- display_values(metadata[[label_col]])
  batches <- lapply(batch_cols, function(column) display_values(metadata[[column]]))
  names(batches) <- paste0("batch_", batch_cols)
  if (length(batch_cols) > 1L) {
    batches$batch_combined <- do.call(paste, c(batches, list(sep = " | ")))
  }
  lapply(batches, function(batch) table(batch = batch, biology = biology))
}

write_batch_biology_tables <- function(metadata, dataset, label_col, batch_cols, plot_root, table_root, lane) {
  tables <- batch_biology_tables(metadata, label_col, batch_cols)
  dir.create(plot_root, recursive = TRUE, showWarnings = FALSE)
  dir.create(table_root, recursive = TRUE, showWarnings = FALSE)
  for (name in names(tables)) {
    counts <- tables[[name]]
    stem <- paste0(dataset, "_bio_vs_", name)
    wide <- data.frame(batch_level = rownames(counts), as.data.frame.matrix(counts), check.names = FALSE)
    write_batch_analysis_table(wide, file.path(table_root, paste0(stem, "_counts.csv")))
    composition <- as.data.frame(counts, responseName = "n", stringsAsFactors = FALSE)
    composition$pct_within_batch <- as.vector(100 * sweep(counts, 1L, rowSums(counts), "/"))
    composition$pct_within_biology <- as.vector(100 * sweep(counts, 2L, colSums(counts), "/"))
    write_batch_analysis_table(composition, file.path(table_root, paste0(stem, "_composition.csv")))
    composition$label <- ifelse(
      composition$n == 0L, "0",
      sprintf("%d\n(%.0f%%)", composition$n, composition$pct_within_batch)
    )
    batch_title <- if (name == "batch_combined") {
      paste(unlist(batch_cols, use.names = FALSE), collapse = " + ")
    } else {
      substring(name, nchar("batch_") + 1L)
    }
    plot <- ggplot2::ggplot(composition, ggplot2::aes(x = biology, y = batch, fill = pct_within_batch)) +
      ggplot2::geom_tile(color = "grey85", linewidth = 0.25) +
      ggplot2::geom_text(ggplot2::aes(label = label, color = pct_within_batch >= 60), size = 3) +
      ggplot2::scale_color_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
      ggplot2::scale_fill_gradient(low = "white", high = "#2166AC", limits = c(0, 100), name = "% within batch") +
      ggplot2::scale_x_discrete(labels = function(x) stringr::str_wrap(x, width = 22)) +
      ggplot2::scale_y_discrete(limits = rev(rownames(counts))) +
      ggplot2::labs(
        title = paste0(dataset, " - ", lane, " (n = ", sum(counts), " samples)"),
        subtitle = paste0(batch_title, " versus ", label_col),
        x = label_col, y = batch_title,
        caption = "Cells show sample counts and within-batch percentages. Missing labels are retained as <NA>."
      ) +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(panel.grid = ggplot2::element_blank())
    path <- file.path(plot_root, paste0(stem, ".pdf"))
    ggplot2::ggsave(path, plot, width = 14, height = max(4.5, 2.5 + 0.4 * nrow(counts)), units = "in", device = "pdf")
    if (!file.exists(path) || file.info(path)$size <= 0L) .batch_stop("empty bio/batch heatmap: ", path)
  }
  invisible(tables)
}

# A metadata-only report from the current final lane, independent of distances
# and the historical mixed-source result manifest.
write_batch_biology_report <- function(nas_root, source_root, datasets, dataset_order, plot_root, table_root) {
  provenance <- lapply(dataset_order, function(dataset) {
    relative <- file.path("metadata", paste0(dataset, "_sample_metadata.feather"))
    path <- file.path(nas_root, relative)
    if (!file.exists(path) || file.info(path)$size <= 0L) .batch_stop("missing sample metadata: ", path)
    fields <- .batch_sidecar_fields(path)
    if (!identical(fields$PATH, file.path(source_root, relative)) ||
        !identical(tolower(fields$MD5), tolower(unname(tools::md5sum(path)))) ||
        !identical(fields$SIZE, as.character(file.info(path)$size))) {
      .batch_stop("sample metadata ownership/checksum/size mismatch: ", path)
    }
    metadata <- as.data.frame(arrow::read_feather(path))
    config <- datasets[[dataset]]
    # Canonical Sample may be sanitized relative to the original sample column.
    # Bind it to the Stage 5 summary rather than comparing raw obs identifiers.
    summary_relative <- file.path("results", paste0(dataset, "_batch_effect_corrected_final_metadata.rds"))
    summary_path <- file.path(nas_root, summary_relative)
    summary_fields <- .batch_sidecar_fields(summary_path)
    if (!identical(summary_fields$PATH, file.path(source_root, summary_relative)) ||
        !identical(tolower(summary_fields$MD5), tolower(unname(tools::md5sum(summary_path)))) ||
        !identical(summary_fields$SIZE, as.character(file.info(summary_path)$size))) {
      .batch_stop("sample summary ownership/checksum/size mismatch: ", summary_path)
    }
    summary <- readRDS(summary_path)
    if (!identical(as.character(metadata$Sample), names(summary$labels)) ||
        !identical(.batch_values(metadata[[config$label_col]]), .batch_values(summary$labels))) {
      .batch_stop(dataset, ": sample metadata disagrees with the Stage 5 sample universe/labels")
    }
    write_batch_biology_tables(
      metadata, dataset, config$label_col, config$batch_col,
      plot_root, table_root, lane = "current cohort"
    )
    if (dataset == "Kidney_KPMP_full") {
      # Anatomy is a diagnostic grouping, never a correction-column override.
      write_batch_biology_tables(
        metadata, dataset, config$label_col, "region.l1",
        plot_root, table_root, lane = "current cohort; anatomical region"
      )
    }
    data.frame(
      dataset = dataset, n_samples = nrow(metadata), sample_col = config$sample_col,
      biological_column = config$label_col,
      batch_columns = paste(unlist(config$batch_col, use.names = FALSE), collapse = " | "),
      metadata_path = path, source_path = fields$PATH, metadata_md5 = fields$MD5,
      metadata_summary_path = summary_path, metadata_summary_md5 = summary_fields$MD5,
      stringsAsFactors = FALSE
    )
  })
  provenance <- do.call(rbind, provenance)
  write_batch_analysis_table(provenance, file.path(table_root, "bio_vs_batch_provenance.csv"))
  invisible(provenance)
}

# Current release reporting is deliberately separate from the strict historical
# manifest parsers above. Only the finite reviewed ledger supplies artifacts.
batch_release_method_keys <- function(view) {
  if (!view %in% c("batch_effect_uncorrected", "batch_effect_corrected"))
    stop("Unknown batch report view")
  methods <- c(.batch_method_names(), "ECODA_authors_HR_NULL")
  if (view == "batch_effect_corrected") {
    methods <- append(methods[methods != "ECODA_seuratres_2"],
      c("ecoda_unsupervised_harmony", "ecoda_unsupervised_harmony_limma"), after = 1L)
  }
  methods
}

batch_release_grid <- function(datasets, view) {
  # _debug is a verification cohort, never a physical report cohort.
  enabled <- setdiff(names(datasets)[vapply(datasets, function(ds) isTRUE(ds$use_for_batch_effect), logical(1))], "_debug")
  if (length(enabled) != 8L) stop("Current batch release requires eight enabled physical cohorts")
  grid <- do.call(rbind, lapply(enabled, function(dataset) {
    ds <- datasets[[dataset]]
    axes <- names(ds$evaluation_labels)
    expand.grid(dataset = dataset, view = view, evaluation_id = axes,
      method_key = batch_release_method_keys(view), metric = evaluation_metrics(),
      stringsAsFactors = FALSE)
  }))
  if (length(unique(paste(grid$dataset, grid$evaluation_id))) != 9L ||
      nrow(grid) != if (view == "batch_effect_uncorrected") 360L else 405L)
    stop("Batch report requires nine evaluation entries and the exact five-metric grid")
  grid
}

read_batch_release_control <- function(path, md5, view, config_path = "datasets.json") {
  .analysis_checked_file(path, md5)
  control <- readRDS(path)
  .analysis_checked_file(path, md5)
  if (!is.list(control) || !identical(control$schema, "ecoda_batch_analysis_release_v1") ||
      !identical(control$status, "approved") || !is.character(control$release_id) ||
      length(control$release_id) != 1L || !nzchar(control$release_id))
    stop("Explicit approved batch release control is required")
  datasets <- read_datasets_json(config_path, view = view)
  grid <- batch_release_grid(datasets, view)
  expected <- unique(grid[c("dataset", "view", "method_key")])
  metadata <- unique(expected[c("dataset", "view")]); metadata$method_key <- "__sample_metadata__"
  expected <- rbind(expected, metadata)
  selected <- control$expected_scope[control$expected_scope$view == view, , drop = FALSE]
  ledger <- control$ledger[control$ledger$view == view, , drop = FALSE]
  if (anyDuplicated(.analysis_key(selected)) || !setequal(.analysis_key(selected), .analysis_key(expected)) ||
      !is.logical(selected$require_new) || anyNA(selected$require_new) || !all(selected$require_new))
    stop("Current batch release must declare every method and metadata row as required new")
  # Full receipt/identity validation precedes any score or figure work.
  validate_analysis_release(ledger, selected, require_projection = TRUE)
  control$ledger <- ledger; control$expected_scope <- selected
  control$datasets <- datasets[unique(grid$dataset)]; control$view <- view
  control$expected_grid <- grid; control$control_md5 <- md5
  control
}

load_batch_release_dataset <- function(control, dataset, score_fn = calc_sep_score) {
  selected <- control$expected_scope[control$expected_scope$dataset == dataset, , drop = FALSE]
  rows <- control$ledger[control$ledger$dataset == dataset, , drop = FALSE]
  if (!nrow(selected) || !dataset %in% names(control$datasets)) stop("Dataset is outside batch release")
  if (length(unique(selected$current_input_md5)) != 1L)
    stop("Method/metadata rows must establish one cohort input identity")
  loaded <- load_analysis_release(rows, selected, require_projection = TRUE)
  keys <- vapply(loaded, function(entry) entry$source$method_key, character(1))
  loaded <- setNames(loaded, keys)
  metadata_entry <- loaded[["__sample_metadata__"]]
  metadata <- metadata_entry$result$metadata
  id_col <- metadata_entry$source$sample_id_col
  ids <- as.character(metadata[[id_col]])
  metadata$Sample <- ids; rownames(metadata) <- ids
  ds <- control$datasets[[dataset]]
  axis_columns <- unlist(ds$evaluation_labels)
  if (!all(c(axis_columns, unlist(ds$batch_col)) %in% names(metadata)))
    stop("Release metadata lacks configured evaluation or technical fields")
  evaluations <- lapply(axis_columns, function(column) setNames(as.character(metadata[[column]]), ids))
  primary <- names(axis_columns)[axis_columns == ds$label_col]
  if (length(primary) != 1L) stop("Primary evaluation must resolve to exactly one configured axis")
  methods <- list(); evaluation_results <- list(); score_rows <- list()
  for (method in batch_release_method_keys(control$view)) {
    entry <- loaded[[method]]
    if (is.null(entry)) stop("Missing required batch release method: ", method)
    if (!setequal(attr(evaluation_distance(entry$result$dist_mat), "Labels"), ids))
      stop("Method distances do not match the current metadata sample universe")
    evaluated <- evaluate_release_result(entry$result, dataset, control$view, method,
      evaluations, primary, is_null = method == "ECODA_authors_HR_NULL",
      null_seeds = c(tissue = 124L), stored_policy = entry$receipt$scoring_policy,
      source_identity = entry$identity, score_fn = score_fn)
    # Align metadata to a common sample order, never intersect or pad methods.
    distance <- as.dist(as.matrix(evaluated$dist_mat)[ids, ids, drop = FALSE])
    methods[[method]] <- list(dist_mat = distance, labels = entry$result$labels,
      scores = entry$result$scores, path = entry$source$artifact_path)
    evaluation_results[[method]] <- evaluated
    score_rows[[method]] <- evaluated$scores
  }
  score_frame <- do.call(rbind, score_rows)
  aggregated <- aggregate_evaluation_scores(score_frame,
    control$expected_grid[control$expected_grid$dataset == dataset, , drop = FALSE])
  list(dataset = dataset, view = control$view, metadata = metadata, sample_ids = ids,
    label_col = ds$label_col, evaluations = evaluations, primary_evaluation = primary,
    methods = methods, evaluated = evaluation_results, scores = score_frame, entry_means = aggregated$entries,
    registry = batch_candidate_registry(control$datasets, dataset))
}

score_batch_release <- function(control, score_fn = calc_sep_score) {
  tables <- list(); provenance <- list()
  for (dataset in names(control$datasets)) {
    result <- load_batch_release_dataset(control, dataset, score_fn)
    tables[[dataset]] <- result$scores
    provenance[[dataset]] <- lapply(result$evaluated, function(x) x$provenance)
    rm(result) # Release each cohort's metadata/distances before reading the next.
  }
  ranked <- aggregate_evaluation_scores(do.call(rbind, tables), control$expected_grid)
  ranked$provenance <- provenance
  ranked$release_id <- control$release_id; ranked$control_md5 <- control$control_md5
  ranked
}

plot_batch_release_mds <- function(result, batch_cols, method_labels, score_fn = calc_sep_score,
                                   individual_metrics = FALSE) {
  methods <- setdiff(names(method_labels), "ECODA_authors_HR_NULL")
  grouping <- result$evaluations
  names(grouping) <- ifelse(names(grouping) == result$primary_evaluation, "biological", paste0("evaluation_", names(grouping)))
  for (column in unlist(batch_cols)) grouping[[paste0("batch_", column)]] <- result$metadata[[column]]
  if (length(batch_cols) > 1L) {
    values <- lapply(result$metadata[unlist(batch_cols)], .batch_values)
    combined <- do.call(paste, c(values, sep = " | "))
    combined[!Reduce(`&`, lapply(values, function(x) !is.na(x)))] <- NA_character_
    grouping$batch_combined <- combined
  }
  bases <- lapply(methods, function(method) plot_mds(result$methods[[method]]$dist_mat,
    grouping[[1]], title = method_labels[[method]], cluster_score = FALSE,
    mod_score = FALSE, sil_score = FALSE, anosim_score = FALSE) + ggplot2::aes(shape = NULL))
  panels <- lapply(names(grouping), function(name) {
    plots <- lapply(seq_along(methods), function(i) {
      plot <- bases[[i]]; plot$data$Cluster <- factor(grouping[[name]], exclude = NULL)
      axis <- if (name == "biological") result$primary_evaluation else sub("^evaluation_", "", name)
      if (axis %in% names(result$evaluations)) {
        table <- result$evaluated[[methods[i]]]$scores
        selected <- table[table$evaluation_id == axis, , drop = FALSE]
        values <- selected$value[match(evaluation_metrics(), selected$metric)]
        entry <- result$entry_means[result$entry_means$evaluation_id == axis &
                                     result$entry_means$method_key == methods[i], , drop = FALSE]
        if (nrow(entry) != 1L || !is.finite(entry$mean_score)) stop("Missing scaled MDS evaluation mean")
        subtitle <- if (individual_metrics) .batch_metric_subtitle(values) else
          sprintf("ANOSIM (raw): %.2f\nScaled mean (five metrics): %.2f", values[1], entry$mean_score)
      } else {
        labels <- .batch_values(grouping[[name]]); keep <- !is.na(labels)
        groups <- length(unique(labels[keep]))
        if (sum(keep) > groups && groups >= 2L) {
          values <- unlist(score_fn(as.dist(as.matrix(result$methods[[methods[i]]]$dist_mat)[keep, keep]),
                                    labels[keep])[evaluation_metrics()])
          subtitle <- if (individual_metrics) .batch_metric_subtitle(values) else
            sprintf("Raw ANOSIM: %.2f; Modularity: %.2f\nRaw ARI: %.2f; Silhouette: %.2f\nRaw LISI separation: %.2f",
                    values[1], values[2], values[3], values[4], values[5])
        } else {
          reason <- if (groups == 1L) "one level" else if (groups == 0L) "no recorded levels" else "no within-level replication"
          subtitle <- paste0("Technical labels: unscorable (", reason, ")")
        }
      }
      plot + ggplot2::labs(subtitle = subtitle, color = name)
    })
    patchwork::wrap_plots(plots, ncol = 2, guides = "collect") + patchwork::plot_annotation(title = result$dataset, subtitle = name)
  })
  setNames(panels, names(grouping))
}

.batch_metric_subtitle <- function(values) {
  if (length(values) != 5L || any(!is.finite(values))) stop("MDS requires five finite individual metrics")
  sprintf("ANOSIM: %.2f; Modularity (knn3): %.2f\nARI: %.2f; Silhouette: %.2f\nLISI separation: %.2f",
          values[1], values[2], values[3], values[4], values[5])
}

.batch_release_pairing <- function(uncorrected, corrected, method_labels) {
  if (!identical(uncorrected$dataset, corrected$dataset) || !identical(uncorrected$sample_ids, corrected$sample_ids) ||
      !identical(uncorrected$evaluations, corrected$evaluations)) stop("Paired batch release cohorts/evaluations must match exactly")
  methods <- setdiff(names(method_labels), "ECODA_authors_HR_NULL")
  if (anyNA(method_labels) || anyDuplicated(names(method_labels)) || !length(methods))
    stop("Paired batch methods require unique named display labels")
  mapping <- setNames(methods, methods)
  mapping[intersect(names(mapping), c("ecoda_unsupervised_harmony", "ecoda_unsupervised_harmony_limma"))] <- "ECODA_seuratres_2"
  if (!all(names(mapping) %in% names(corrected$methods)) || !all(mapping %in% names(uncorrected$methods)))
    stop("Missing method endpoint in paired batch release")
  mapping
}

plot_batch_release_comparison <- function(uncorrected, corrected, batch_cols, method_labels, score_fn = calc_sep_score) {
  mapping <- .batch_release_pairing(uncorrected, corrected, method_labels)
  method_labels <- method_labels[names(mapping)]
  left_labels <- method_labels[!duplicated(mapping)]; names(left_labels) <- unname(mapping[!duplicated(mapping)])
  left <- plot_batch_release_mds(uncorrected, batch_cols, left_labels, score_fn, individual_metrics = TRUE)
  right <- plot_batch_release_mds(corrected, batch_cols, method_labels, score_fn, individual_metrics = TRUE)
  left_methods <- setdiff(names(left_labels), "ECODA_authors_HR_NULL")
  right_methods <- setdiff(names(method_labels), "ECODA_authors_HR_NULL")
  wrap_method_title <- function(label) {
    gsub("_ ", "_", paste(strwrap(gsub("_", "_ ", unname(label), fixed = TRUE), width = 26),
                         collapse = "\n"), fixed = TRUE)
  }
  panels <- lapply(names(right), function(group) {
    plots <- unlist(lapply(seq_along(right_methods), function(i) {
      lp <- left[[group]][[match(mapping[right_methods[i]], left_methods)]]
      rp <- right[[group]][[i]]
      limits <- unique(c(levels(lp$data$Cluster), levels(rp$data$Cluster)))
      list(lp + ggplot2::labs(title = paste(wrap_method_title(method_labels[right_methods[i]]), "Uncorrected", sep = "\n")) + ggplot2::scale_color_discrete(limits = limits, drop = FALSE),
           rp + ggplot2::labs(title = paste(wrap_method_title(method_labels[right_methods[i]]), "Corrected", sep = "\n")) + ggplot2::scale_color_discrete(limits = limits, drop = FALSE))
    }), recursive = FALSE)
    patchwork::wrap_plots(plots, ncol = 2, widths = c(1, 1), guides = "collect") + patchwork::plot_annotation(title = corrected$dataset, subtitle = group)
  })
  setNames(panels, names(right))
}

# Compact paired scores only: release metadata/distances stay cohort-local.
batch_release_arrow_scores <- function(uncorrected, corrected, batch_cols, method_labels,
                                       score_fn = calc_sep_score) {
  mapping <- .batch_release_pairing(uncorrected, corrected, method_labels)
  columns <- unlist(batch_cols, use.names = FALSE)
  if (!length(columns) || !all(columns %in% names(uncorrected$metadata)) ||
      !all(columns %in% names(corrected$metadata))) stop("Arrow plots require configured batch metadata")
  for (column in columns) {
    left <- .batch_values(uncorrected$metadata[[column]])
    right <- .batch_values(corrected$metadata[[column]])
    if (anyNA(left) || !identical(left, right)) stop("Paired batch labels must be complete and identical")
  }
  varying <- columns[vapply(columns, function(column)
    length(unique(.batch_values(corrected$metadata[[column]]))) > 1L, logical(1))]
  if (length(varying) != 1L) stop("Arrow plots require exactly one nonconstant configured batch column")
  batch_column <- varying[[1L]]
  # Descriptive rescoring must not alter the resident plotting session's RNG.
  had_rng <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_rng) saved_rng <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_rng) assign(".Random.seed", saved_rng, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  metrics <- evaluation_metrics()
  batch_values <- function(result, methods) {
    setNames(lapply(methods, function(method) {
      distance <- evaluation_distance(result$methods[[method]]$dist_mat)
      if (!identical(attr(distance, "Labels"), result$sample_ids)) stop("Arrow distance/sample order mismatch")
      values <- unlist(score_fn(distance, result$metadata[[batch_column]])[metrics])
      if (length(values) != length(metrics) || any(!is.finite(values)))
        stop("Arrow plots require five finite batch separation scores")
      unname(values)
    }), methods)
  }
  left_batch <- batch_values(uncorrected, unique(unname(mapping)))
  right_batch <- batch_values(corrected, names(mapping))
  biological_values <- function(result, method, axis) {
    table <- result$evaluated[[method]]$scores
    table <- table[table$evaluation_id == axis, , drop = FALSE]
    if (nrow(table) != length(metrics) || anyDuplicated(table$metric) || !setequal(table$metric, metrics))
      stop("Arrow biological endpoint requires an exact five-metric grid")
    values <- table$value[match(metrics, table$metric)]
    if (any(!is.finite(values))) stop("Nonfinite biological arrow endpoint")
    values
  }
  rows <- lapply(names(corrected$evaluations), function(axis) {
    do.call(rbind, lapply(names(mapping), function(method) {
      left_method <- unname(mapping[[method]])
      data.frame(dataset = corrected$dataset, evaluation_id = axis,
        batch_column = batch_column, method_key = method, uncorrected_method_key = left_method,
        method_label = unname(method_labels[[method]]), metric = metrics,
        biological_uncorrected = biological_values(uncorrected, left_method, axis),
        biological_corrected = biological_values(corrected, method, axis),
        batch_uncorrected = left_batch[[left_method]], batch_corrected = right_batch[[method]],
        uncorrected_path = uncorrected$methods[[left_method]]$path,
        corrected_path = corrected$methods[[method]]$path, stringsAsFactors = FALSE)
    }))
  })
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

plot_batch_release_arrows <- function(scores, metric, method_labels) {
  if (!metric %in% evaluation_metrics()) stop("Unknown arrow separation metric")
  data <- scores[scores$metric == metric, , drop = FALSE]
  keys <- data[c("dataset", "evaluation_id", "method_key")]
  endpoints <- c("biological_uncorrected", "biological_corrected", "batch_uncorrected", "batch_corrected")
  if (!nrow(data) || anyDuplicated(keys) || any(!is.finite(as.matrix(data[endpoints]))) ||
      any(data$method_key == "ECODA_authors_HR_NULL")) stop("Invalid paired arrow score table")
  methods <- setdiff(names(method_labels), "ECODA_authors_HR_NULL")
  if (!setequal(unique(data$method_key), methods)) stop("Arrow method labels do not match selected methods")
  data$method <- factor(data$method_key, levels = methods, labels = unname(method_labels[methods]))
  entry <- paste(data$dataset, data$evaluation_id, sep = " / ")
  data$entry <- factor(entry, levels = unique(entry))
  points <- rbind(
    transform(data, biological = biological_uncorrected, batch = batch_uncorrected, state = "Uncorrected"),
    transform(data, biological = biological_corrected, batch = batch_corrected, state = "Corrected"))
  label <- c(anosim_score = "ANOSIM", mod_knn3_score = "Modularity (knn3)",
    cluster_score = "ARI", sil_score = "Silhouette", lisi_score = "LISI")[[metric]]
  ggplot2::ggplot(data, ggplot2::aes(colour = method)) +
    ggplot2::geom_segment(ggplot2::aes(x = biological_uncorrected, y = batch_uncorrected,
      xend = biological_corrected, yend = batch_corrected), linewidth = .5,
      arrow = grid::arrow(length = grid::unit(2, "mm")), show.legend = FALSE) +
    ggplot2::geom_point(data = points, ggplot2::aes(x = biological, y = batch, shape = state), size = 2) +
    ggplot2::facet_wrap(~entry, ncol = 3) +
    ggplot2::scale_shape_manual(values = c(Uncorrected = 1, Corrected = 16)) +
    ggplot2::scale_x_continuous(breaks = scales::breaks_pretty(n = 4), labels = scales::label_number(accuracy = .01)) +
    ggplot2::scale_y_continuous(breaks = scales::breaks_pretty(n = 4), labels = scales::label_number(accuracy = .01)) +
    ggplot2::labs(x = paste0("Biological separation score (", label, ")"),
      y = paste0("Batch separation score (", label, ")"), colour = "Method", shape = NULL) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(legend.position = "bottom", strip.text = ggplot2::element_text(size = 9)) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2, byrow = TRUE))
}

write_batch_release_artifact <- function(value, path, csv = FALSE) {
  if (file.exists(path)) {
    validate_batch_artifact(path, "derived release artifact")
    previous <- if (csv) read.csv(path, check.names = FALSE) else readRDS(path)
    if (!isTRUE(all.equal(previous, value, check.attributes = FALSE)))
      stop("Derived release output changed; select a new release/output identity: ", path)
    return(invisible(path))
  }
  if (file.exists(paste0(path, ".md5"))) stop("Orphan checksum blocks create-only release publication: ", path)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path <- normalizePath(path, mustWork = FALSE)
  temporary <- tempfile(".batch-release-", dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  if (csv) utils::write.csv(value, temporary, row.names = FALSE) else saveRDS(value, temporary)
  if (!file.link(temporary, path)) stop("Create-only derived release publication failed: ", path)
  .batch_write_checksum(path)
  validate_batch_artifact(path, "derived release artifact")
  invisible(path)
}

check_local_sidecar <- function(path) {
  path <- normalizePath(path, mustWork = TRUE)
  fields <- .batch_sidecar_fields(path)
  stopifnot(
    identical(tolower(fields$MD5), tolower(unname(tools::md5sum(path)))),
    identical(as.character(fields$SIZE), as.character(file.info(path)$size)),
    identical(basename(fields$PATH), basename(path))
  )
  path
}

read_dist_feather_strict <- function(path, sample_ids) {
  check_local_sidecar(path)
  tbl <- as.data.frame(arrow::read_feather(path), check.names = FALSE)
  stopifnot("__index_level_0__" %in% names(tbl))
  rids <- as.character(tbl[["__index_level_0__"]])
  tbl[["__index_level_0__"]] <- NULL
  cids <- as.character(colnames(tbl))
  mat <- as.matrix(tbl)
  storage.mode(mat) <- "double"
  rownames(mat) <- rids
  colnames(mat) <- cids
  stopifnot(
    identical(rids, cids),
    setequal(rids, sample_ids),
    length(rids) == length(sample_ids),
    all(is.finite(mat)),
    all(mat >= 0),
    max(abs(diag(mat))) <= 1e-10,
    max(abs(mat - t(mat))) <= 1e-10
  )
  stats::as.dist(mat[sample_ids, sample_ids, drop = FALSE])
}

read_rds_bundle_strict <- function(path, key, sample_ids) {
  check_local_sidecar(path)
  obj <- readRDS(path)
  bundle <- if (!is.null(obj[[key]]) && is.list(obj[[key]])) obj[[key]] else obj
  stopifnot(is.list(bundle), !is.null(bundle$dist_mat))
  dmat <- as.matrix(bundle$dist_mat)
  ids <- rownames(dmat)
  stopifnot(
    !is.null(ids),
    identical(ids, colnames(dmat)),
    setequal(ids, sample_ids),
    all(is.finite(dmat)),
    all(dmat >= 0),
    max(abs(diag(dmat))) <= 1e-10,
    max(abs(dmat - t(dmat))) <= 1e-10
  )
  bundle$dist_mat <- stats::as.dist(dmat[sample_ids, sample_ids, drop = FALSE])
  bundle
}

load_local_stage5_view <- function(dataset, view_name, dir, label_col, batch_col, expected_n) {
  subdir <- if (view_name == "batch_effect_uncorrected") "uncorrected_final" else "corrected_final"
  base <- file.path(dir, subdir)
  meta_path <- check_local_sidecar(file.path(base, "metadata", paste0(dataset, "_sample_metadata.feather")))
  meta <- as.data.frame(arrow::read_feather(meta_path), stringsAsFactors = FALSE)
  ids <- as.character(meta$Sample)
  stopifnot(
    length(ids) == as.integer(expected_n),
    !anyDuplicated(ids),
    all(c("Sample", label_col, batch_col) %in% names(meta))
  )
  rownames(meta) <- ids
  true_bio <- stats::setNames(as.character(meta[[label_col]]), ids)

  methods_vec <- batch_release_method_keys(view_name)
  method_objs <- list()
  for (mk in methods_vec) {
    if (mk %in% c("MrVI_hvg2000", "PILOT_hvg2000", "QOT_hvg2000")) {
      short_py <- tolower(sub("_hvg2000$", "", mk))
      fpath <- file.path(base, "embeddings", paste0(dataset, "_", view_name, "_final_hvg2000_highres_", short_py, "_dists.feather"))
      d <- read_dist_feather_strict(fpath, ids)
      bundle <- list(dist_mat = d, labels = true_bio, feat_mat = NULL, scores = NULL)
      path_used <- fpath
    } else {
      rpath <- file.path(base, "results", paste0(dataset, "_", view_name, "_final_", mk, ".rds"))
      bundle <- read_rds_bundle_strict(rpath, mk, ids)
      path_used <- rpath
    }
    method_objs[[mk]] <- list(
      dist_mat = bundle$dist_mat,
      feat_mat = if (!is.null(bundle$feat_mat)) as.matrix(bundle$feat_mat)[ids, , drop = FALSE] else NULL,
      labels = if (mk == "ECODA_authors_HR_NULL" && !is.null(bundle$labels)) bundle$labels else true_bio,
      scores = bundle$scores,
      path = path_used
    )
  }

  list(
    dataset = dataset,
    view = view_name,
    metadata = meta,
    sample_ids = ids,
    label_col = label_col,
    batch_col = batch_col,
    evaluations = list(primary = true_bio),
    primary_evaluation = "primary",
    methods = method_objs
  )
}

becm_screen_clr <- function(clr, batch) {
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
    val <- if (length(unique(y)) == 1L) {
      list(statistic = 0, p.value = 1)
    } else if (nlevels(group) == 2L) {
      stats::wilcox.test(y ~ group, exact = FALSE, correct = TRUE)
    } else {
      stats::kruskal.test(y ~ group)
    }
    meds <- tapply(y, group, stats::median)
    data.frame(
      cell_type = colnames(clr)[j],
      p = val$p.value,
      statistic = unname(val$statistic),
      median_clr_range = max(meds) - min(meds),
      stringsAsFactors = FALSE
    )
  })
  res <- do.call(rbind, rows)
  res$p_bh <- stats::p.adjust(res$p, "BH")
  stopifnot(all(is.finite(res$p)), all(is.finite(res$p_bh)))
  res
}

becm_drop_clr <- function(clr, screen, cutoff = 2.0) {
  stopifnot(identical(colnames(clr), screen$cell_type))
  sig <- screen$p_bh < 0.05
  keep <- !(sig & screen$median_clr_range >= cutoff)
  stopifnot(sum(keep) >= 2L)
  feats <- clr[, keep, drop = FALSE]
  feats <- feats - rowMeans(feats)
  list(
    feat_mat = feats,
    dist_mat = stats::dist(feats),
    n_initial = ncol(clr),
    n_significant = sum(sig),
    n_dropped = sum(!keep),
    n_remaining = sum(keep),
    status = "PASS"
  )
}

compute_mds_coords <- function(dist_obj, ids) {
  d <- as.matrix(dist_obj)[ids, ids, drop = FALSE]
  res <- stats::cmdscale(stats::as.dist(d), k = 2, eig = TRUE)
  eig <- res$eig
  pos <- sum(eig[eig > 0])
  pct <- if (pos > 0) signif(100 * eig[1:2] / pos, 2L) else c(0, 0)
  pts <- res$points
  if (ncol(pts) < 2L) pts <- cbind(pts, 0)
  list(
    coords = data.frame(Sample = ids, MDS1 = pts[, 1], MDS2 = pts[, 2], stringsAsFactors = FALSE),
    pct = pct
  )
}
