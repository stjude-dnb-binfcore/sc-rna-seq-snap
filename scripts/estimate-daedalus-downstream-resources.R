#!/usr/bin/env Rscript
################################################################################
# estimate-daedalus-downstream-resources.R
#
# Estimate LSF / future.globals resources for modules from upstream onwards.
# Baseline: 8 samples x 50,000 cells.
#
# Usage:
#   Rscript scripts/estimate-daedalus-downstream-resources.R \
#     --daedalus-root /path/to/pipeline \
#     --output inputs/generated_downstream.json \
#     [--update-yaml] \
#     [--yaml-in-place]
#
# By default --update-yaml writes inputs/project_parameters.generated.yaml and
# leaves project_parameters.Config.yaml (your master template) unchanged.
# Use --yaml-in-place to overwrite the master file (creates .orig backup first).
################################################################################

suppressPackageStartupMessages({
  if (!requireNamespace("yaml", quietly = TRUE)) stop("Install yaml: install.packages('yaml')")
  library(yaml)
})

`%||%` <- function(a, b) {
  if (is.null(a)) return(b)
  if (length(a) == 1L && (is.na(a) || (is.character(a) && !nzchar(a)))) return(b)
  a
}

#' Resolve a configured .sif path (handles ./foo, mistaken ./research/..., and defaults).
resolve_local_sif_path <- function(image, daedalus_root) {
  daedalus_root <- normalizePath(daedalus_root, winslash = "/", mustWork = TRUE)
  default_sif <- file.path(daedalus_root, "rstudio_4.4.0_seurat_4.4.0_latest.sif")
  if (is.null(image) || !nzchar(image)) {
    return(normalizePath(default_sif, winslash = "/", mustWork = FALSE))
  }

  path <- sub("^file://", "", image)
  path <- sub("^\\./", "", path)
  if (startsWith(path, "/")) {
    out <- normalizePath(path, winslash = "/", mustWork = FALSE)
  } else if (grepl("^(research|research_jude|hpcf)/", path)) {
    # e.g. ./research/dept/.../project/rstudio.sif saved as a relative path
    out <- normalizePath(paste0("/", path), winslash = "/", mustWork = FALSE)
  } else {
    out <- normalizePath(file.path(daedalus_root, path), winslash = "/", mustWork = FALSE)
  }

  if (!file.exists(out) && file.exists(default_sif)) {
    out <- normalizePath(default_sif, winslash = "/", mustWork = TRUE)
  }
  out
}

#' Sprocket lsf_apptainer treats bare paths as docker:// URIs. Local images need file://.
sprocket_container_uri <- function(image, daedalus_root) {
  if (is.null(image) || !nzchar(image)) return(image)
  if (grepl("^[a-zA-Z][a-zA-Z0-9+.-]*://", image) && !startsWith(image, "file://")) {
    return(image)
  }

  is_file_path <- grepl("\\.sif$", image, ignore.case = TRUE) ||
    startsWith(image, "file://") ||
    startsWith(image, "/") ||
    startsWith(image, "./") ||
    startsWith(image, "../")
  if (!is_file_path) return(image)

  path <- resolve_local_sif_path(image, daedalus_root)
  if (!file.exists(path)) {
    stop("Container image does not exist: ", path)
  }
  paste0("file://", path)
}

parse_args <- function(args) {
  out <- list(
    daedalus_root = NULL,
    output = NULL,
    update_yaml = FALSE,
    yaml_in_place = FALSE,
    yaml_output = NULL,
    estimated_cells_per_sample = NULL,
    allow_pending_cellranger = FALSE
  )
  i <- 1L
  while (i <= length(args)) {
    key <- args[[i]]
    if (key == "--daedalus-root") { i <- i + 1L; out$daedalus_root <- args[[i]] }
    else if (key == "--output") { i <- i + 1L; out$output <- args[[i]] }
    else if (key == "--yaml-output") { i <- i + 1L; out$yaml_output <- args[[i]] }
    else if (key == "--update-yaml") out$update_yaml <- TRUE
    else if (key == "--yaml-in-place") out$yaml_in_place <- TRUE
    else if (key == "--estimated-cells-per-sample") { i <- i + 1L; out$estimated_cells_per_sample <- as.integer(args[[i]]) }
    else if (key == "--allow-pending-cellranger") out$allow_pending_cellranger <- TRUE
    else stop("Unknown argument: ", key)
    i <- i + 1L
  }
  if (is.null(out$daedalus_root)) stop("--daedalus-root is required")
  out
}

apply_resource_profile <- function(cfg, res, cellranger = NULL) {
  cfg$resource_profile <- list(
    num_samples = res$num_samples,
    estimated_cells_per_sample = res$estimated_cells_per_sample,
    total_estimated_cells = res$total_estimated_cells,
    resource_tier = res$resource_tier,
    scale_factor = res$scale_factor,
    container_image = cfg$resource_profile$container_image,
    cell_count_source = res$cell_count_source %||% "yaml_or_default"
  )
  if (!is.null(cellranger) && identical(cellranger$source, "cellranger_metrics")) {
    cfg$resource_profile$cellranger_total_cells <- cellranger$total_cells
    cfg$resource_profile$cellranger_max_cells_per_sample <- cellranger$estimated_cells_per_sample_max
  }
  cfg$resource_profile$biological_validation_cpu <- res$biological_validation_cpu
  cfg$resource_profile$biological_validation_memory_gb <- res$biological_validation_memory_gb
  cfg$resource_profile$launcher_memory_gb <- res$launcher_memory_gb
  cfg$future_globals_value_upstream <- res$upstream_future_globals_gib
  cfg$future_globals_value_integrative <- res$integrative_future_globals_gib
  cfg$future_globals_value_clustering <- res$cluster_future_globals_gib
  cfg$future_globals_value_contamination <- res$contamination_future_globals_gib
  cfg$future_globals_value_dego <- res$de_go_future_globals_gib
  cfg
}

write_updated_yaml <- function(cfg, master_path, yaml_output, yaml_in_place) {
  generated_default <- file.path(dirname(master_path), "inputs", "project_parameters.generated.yaml")
  out_path <- yaml_output %||% generated_default

  if (isTRUE(yaml_in_place)) {
    backup_path <- paste0(master_path, ".orig")
    if (!file.exists(backup_path)) {
      file.copy(master_path, backup_path)
      cat("Preserved master template at", backup_path, "\n")
    }
    write_yaml(cfg, master_path)
    cat("Updated resource values in-place:", master_path, "\n")
    return(invisible(master_path))
  }

  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  write_yaml(cfg, out_path)
  cat("Wrote resource overlay (master unchanged):", out_path, "\n")
  cat("  Master template:", master_path, "\n")
  invisible(out_path)
}

count_metadata_samples <- function(metadata_path) {
  if (!file.exists(metadata_path)) { warning("Metadata not found — using 8 samples"); return(8L) }
  length(sample_ids_from_metadata(metadata_path))
}

sample_ids_from_metadata <- function(metadata_path) {
  if (!file.exists(metadata_path)) stop("Metadata not found: ", metadata_path)
  md <- suppressWarnings(read.delim(metadata_path, stringsAsFactors = FALSE))
  if (!"ID" %in% colnames(md)) stop("Metadata must contain an ID column")
  sort(unique(trimws(as.character(md$ID))))
}

PLANNED_CELLS_PER_SAMPLE_DEFAULT <- 50000L
CELLRANGER_ESTIMATED_CELLS_COLUMN <- "Estimated Number of Cells"

parse_cellranger_metrics <- function(metrics_path) {
  missing <- function(status) list(cells = NA_integer_, status = status)
  if (!file.exists(metrics_path)) return(missing("missing_file"))

  tryCatch(
    {
      metrics <- read.csv(metrics_path, check.names = FALSE, stringsAsFactors = FALSE)
      column <- CELLRANGER_ESTIMATED_CELLS_COLUMN
      if (sum(names(metrics) == column) != 1L) return(missing("missing_column"))
      if (nrow(metrics) != 1L) return(missing("invalid_row_count"))

      raw <- gsub(",", "", trimws(as.character(metrics[[column]][[1L]])), fixed = TRUE)
      value <- suppressWarnings(as.numeric(raw))
      if (is.na(value) || !is.finite(value) || value != as.integer(value) || value < 1L) {
        return(list(cells = NA_integer_, status = "invalid_value", raw = raw))
      }
      list(cells = as.integer(value), status = "ok")
    },
    error = function(error) missing("parse_error")
  )
}

cellranger_metrics_warning <- function(sample_id, metrics_path, parsed) {
  msg <- switch(
    parsed$status,
    missing_file = sprintf(
      "Cell Ranger metrics missing for sample %s: %s",
      sample_id, metrics_path
    ),
    parse_error = sprintf(
      "Could not parse metrics CSV for sample %s: %s",
      sample_id, metrics_path
    ),
    missing_column = sprintf(
      "Sample %s metrics CSV has no '%s' column: %s",
      sample_id, CELLRANGER_ESTIMATED_CELLS_COLUMN, metrics_path
    ),
    invalid_row_count = sprintf(
      "Sample %s metrics CSV must have exactly one data row: %s",
      sample_id, metrics_path
    ),
    invalid_value = sprintf(
      "Sample %s has invalid '%s' in %s: %s",
      sample_id, CELLRANGER_ESTIMATED_CELLS_COLUMN, metrics_path,
      parsed$raw %||% "(empty)"
    ),
    sprintf("Cell Ranger metrics unusable for sample %s: %s", sample_id, metrics_path)
  )
  warning(msg, call. = FALSE)
}

#' Read Cell Ranger metrics_summary.csv under data_dir (one subdir per sample ID).
#' Returns list with per-sample counts and summary stats; source = "cellranger_metrics".
estimate_cells_from_cellranger <- function(data_dir) {
  if (!dir.exists(data_dir)) {
    return(list(
      num_samples = NA_integer_,
      estimated_cells_per_sample = NA_integer_,
      total_cells = NA_integer_,
      per_sample = list(),
      source = "missing_data_dir"
    ))
  }

  sample_dirs <- list.dirs(data_dir, full.names = TRUE, recursive = FALSE)
  per_sample <- list()
  for (d in sample_dirs) {
    sample_id <- basename(d)
    metrics <- file.path(d, "outs", "metrics_summary.csv")
    parsed <- parse_cellranger_metrics(metrics)
    if (identical(parsed$status, "ok")) {
      per_sample[[sample_id]] <- parsed$cells
    } else {
      cellranger_metrics_warning(sample_id, metrics, parsed)
    }
  }

  if (length(per_sample) == 0L) {
    return(list(
      num_samples = NA_integer_,
      estimated_cells_per_sample = NA_integer_,
      total_cells = NA_integer_,
      per_sample = per_sample,
      source = "no_metrics_found"
    ))
  }

  counts <- unlist(per_sample, use.names = TRUE)
  mean_cells <- as.integer(round(mean(counts)))
  list(
    num_samples = length(counts),
    estimated_cells_per_sample = mean_cells,
    estimated_cells_per_sample_max = as.integer(max(counts)),
    total_cells = sum(counts),
    per_sample = per_sample,
    source = "cellranger_metrics"
  )
}

resolve_project_paths <- function(cfg, daedalus_root) {
  daedalus_root <- normalizePath(daedalus_root, winslash = "/", mustWork = TRUE)
  root_dir <- cfg$root_dir %||% daedalus_root
  if (!startsWith(root_dir, "/")) root_dir <- file.path(daedalus_root, root_dir)
  root_dir <- normalizePath(root_dir, winslash = "/", mustWork = FALSE)
  params <- cfg$cellranger_parameters %||% "DefaultParameters"
  data_dir <- cfg$data_dir %||% file.path(
    root_dir, "analyses", "cellranger-analysis", "results",
    "02_cellranger_count", params
  )
  metadata_dir <- cfg$metadata_dir %||% file.path(root_dir, "data", "project_metadata")
  gene_markers_dir <- cfg$gene_markers_dir %||% file.path(root_dir, "data")
  if (!startsWith(data_dir, "/")) data_dir <- file.path(root_dir, data_dir)
  if (!startsWith(metadata_dir, "/")) metadata_dir <- file.path(root_dir, metadata_dir)
  if (!startsWith(gene_markers_dir, "/")) {
    gene_markers_dir <- file.path(root_dir, gene_markers_dir)
  }

  list(
    daedalus_root = daedalus_root,
    root_dir = root_dir,
    data_dir = normalizePath(data_dir, winslash = "/", mustWork = FALSE),
    metadata_dir = normalizePath(metadata_dir, winslash = "/", mustWork = FALSE),
    gene_markers_dir = normalizePath(gene_markers_dir, winslash = "/", mustWork = FALSE),
    container_image = resolve_local_sif_path(
      cfg$resource_profile$container_image %||% "",
      daedalus_root
    )
  )
}

#' Resolve configured project paths and write them to the generated YAML.
populate_project_paths <- function(cfg, daedalus_root) {
  paths <- resolve_project_paths(cfg, daedalus_root)
  cfg$root_dir <- paths$root_dir
  cfg$data_dir <- paths$data_dir
  cfg$metadata_dir <- paths$metadata_dir
  cfg$gene_markers_dir <- paths$gene_markers_dir
  # Cell-types Rmd reads gene_markers_dir_annotation_module; keep in sync with resolved root.
  cfg$gene_markers_dir_annotation_module <- paths$gene_markers_dir
  if (is.null(cfg$resource_profile)) cfg$resource_profile <- list()
  cfg$resource_profile$container_image <- paths$container_image
  cfg
}

workflow_toggles <- function(cfg) {
  wp <- cfg$workflow_profile %||% list()
  list(
    run_fastqc = isTRUE(wp$run_fastqc %||% FALSE),
    run_cellranger = isTRUE(wp$run_cellranger %||% FALSE),
    run_upstream = isTRUE(wp$run_upstream %||% FALSE),
    run_integrative = isTRUE(wp$run_integrative %||% FALSE),
    run_cluster = isTRUE(wp$run_cluster %||% FALSE),
    run_contamination_removal = isTRUE(wp$run_contamination_removal %||% FALSE),
    run_cell_types = isTRUE(wp$run_cell_types %||% FALSE),
    run_clone_phylogeny = isTRUE(wp$run_clone_phylogeny %||% FALSE),
    run_de_go = isTRUE(wp$run_de_go %||% FALSE),
    run_rshiny = isTRUE(wp$run_rshiny %||% FALSE),
    run_project_updates = isTRUE(wp$run_project_updates %||% FALSE),
    run_biological_validation = isTRUE(wp$run_biological_validation %||% FALSE)
  )
}

#' Map workflow_profile toggles to resource keys (matches DownstreamResources in WDL).
WORKFLOW_MODULE_RESOURCES <- list(
  list(toggle = "run_upstream", label = "upstream", future = TRUE),
  list(toggle = "run_integrative", label = "integrative", future = TRUE),
  list(toggle = "run_cluster", label = "cluster", future = TRUE),
  list(toggle = "run_contamination_removal", label = "contamination_removal", prefix = "contamination", future = TRUE),
  list(toggle = "run_cell_types", label = "cell_types", future = FALSE),
  list(toggle = "run_clone_phylogeny", label = "clone_phylogeny", future = FALSE),
  list(toggle = "run_de_go", label = "de_go", future = TRUE),
  list(toggle = "run_rshiny", label = "rshiny", future = FALSE),
  list(toggle = "run_project_updates", label = "project_updates", future = FALSE),
  list(toggle = "run_biological_validation", label = "biological_validation", future = FALSE)
)

print_workflow_profile_preprocessing <- function(toggles) {
  pre <- character(0L)
  if (isTRUE(toggles$run_fastqc)) pre <- c(pre, "fastqc (static LSF)")
  if (isTRUE(toggles$run_cellranger)) pre <- c(pre, "cellranger (static LSF)")
  if (length(pre)) {
    cat("  workflow_profile preprocessing:", paste(pre, collapse = ", "), "\n")
  }
  invisible(NULL)
}

print_workflow_profile_resources <- function(toggles, res) {
  print_workflow_profile_preprocessing(toggles)
  enabled <- Filter(function(m) isTRUE(toggles[[m$toggle]]), WORKFLOW_MODULE_RESOURCES)
  if (!length(enabled)) {
    cat("  workflow_profile: (no downstream modules enabled)\n")
    return(invisible(NULL))
  }

  labels <- vapply(enabled, function(m) m$label, character(1L))
  cat("  workflow_profile enabled:", paste(labels, collapse = ", "), "\n")
  for (m in enabled) {
    prefix <- m$prefix %||% m$label
    cpu <- res[[paste0(prefix, "_cpu")]]
    mem <- res[[paste0(prefix, "_memory_gb")]]
    if (isTRUE(m$future)) {
      fut <- res[[paste0(prefix, "_future_globals_gib")]]
      cat(sprintf("  %s: %s cpu %s GB future: %s GiB\n", m$label, cpu, mem, fut))
    } else {
      cat(sprintf("  %s: %s cpu %s GB\n", m$label, cpu, mem))
    }
  }
  invisible(NULL)
}

LSF_MEMORY_HEADROOM <- 1.2

#' Add headroom so LSF jobs are not killed at the exact memory limit.
apply_lsf_memory_headroom <- function(gb) {
  as.integer(ceiling(as.numeric(gb) * LSF_MEMORY_HEADROOM))
}

compute_resources <- function(num_samples, estimated_cells_per_sample, total_cells_actual = NULL) {
  baseline_samples <- 8L
  baseline_cells <- 50000L
  total_cells <- if (!is.null(total_cells_actual)) {
    as.integer(total_cells_actual)
  } else {
    num_samples * estimated_cells_per_sample
  }
  baseline_total <- baseline_samples * baseline_cells
  sample_scale <- max(1L, as.integer(ceiling(num_samples / baseline_samples)))
  cell_scale <- max(1L, as.integer(ceiling(total_cells / baseline_total)))
  scale <- max(sample_scale, cell_scale)

  res <- list(
    num_samples = num_samples,
    estimated_cells_per_sample = estimated_cells_per_sample,
    total_estimated_cells = total_cells,
    resource_tier = if (scale <= 1L) "default" else if (scale <= 2L) "large" else "xlarge",
    scale_factor = scale,
    upstream_cpu = if (num_samples <= 4L) 8L else if (num_samples <= 12L) 16L else 24L,
    upstream_memory_gb = 30L + (cell_scale - 1L) * 10L,
    upstream_future_globals_gib = 200L + (cell_scale - 1L) * 50L,
    integrative_cpu = if (num_samples <= 8L) 10L else 16L,
    integrative_memory_gb = 96L + (cell_scale - 1L) * 24L,
    integrative_future_globals_gib = 200L + (cell_scale - 1L) * 50L,
    cluster_cpu = if (scale <= 1L) 4L else if (scale <= 2L) 8L else 12L,
    cluster_memory_gb = 48L + (cell_scale - 1L) * 16L,
    cluster_future_globals_gib = 400L + (cell_scale - 1L) * 100L,
    contamination_cpu = 8L,
    contamination_memory_gb = 96L + (cell_scale - 1L) * 24L,
    contamination_future_globals_gib = 400L + (cell_scale - 1L) * 100L,
    cell_types_cpu = 4L,
    cell_types_memory_gb = 64L + (cell_scale - 1L) * 16L,
    clone_phylogeny_cpu = 16L,
    clone_phylogeny_memory_gb = 30L,
    de_go_cpu = 4L,
    de_go_memory_gb = 32L + (cell_scale - 1L) * 8L,
    de_go_future_globals_gib = 200L + (cell_scale - 1L) * 50L,
    rshiny_cpu = 4L,
    rshiny_memory_gb = 30L,
    project_updates_cpu = 1L,
    project_updates_memory_gb = 4L,
    # Post-Sprocket validation loads Seurat RDS objects in Apptainer (peak ~ largest object in RAM).
    biological_validation_cpu = 2L,
    biological_validation_memory_gb = 24L + (cell_scale - 1L) * 16L,
    # Sprocket driver / launcher orchestration only (validation is a separate LSF job when bsub is available).
    launcher_memory_gb = 8L
  )

  for (key in grep("_memory_gb$", names(res), value = TRUE)) {
    res[[key]] <- apply_lsf_memory_headroom(res[[key]])
  }
  res
}

build_cellranger_inputs <- function(
  data_dir,
  cellranger,
  metadata_path = NULL,
  allow_pending = FALSE
) {
  sample_ids <- sort(names(cellranger$per_sample))
  if (!length(sample_ids) && isTRUE(allow_pending) && !is.null(metadata_path)) {
    sample_ids <- sample_ids_from_metadata(metadata_path)
  }
  if (!length(sample_ids)) {
    stop(
      "The static daedalus_from_cellranger workflow requires completed Cell Ranger outputs under:\n  ",
      data_dir
    )
  }

  unname(lapply(sample_ids, function(sample_id) {
    count_output <- normalizePath(
      file.path(data_dir, sample_id, "outs"),
      winslash = "/",
      mustWork = FALSE
    )
    if (!isTRUE(allow_pending)) {
      if (!dir.exists(count_output)) {
        stop("Cell Ranger outs directory not found: ", count_output)
      }
      has_matrix <- file.exists(file.path(count_output, "filtered_feature_bc_matrix.h5")) ||
        dir.exists(file.path(count_output, "filtered_feature_bc_matrix"))
      if (!has_matrix) {
        stop("Cell Ranger output has no filtered feature matrix: ", count_output)
      }
    }
    list(id = sample_id, count_output = count_output)
  }))
}

build_sprocket_inputs <- function(
  daedalus_root,
  container_image,
  notify_email,
  toggles,
  cellranger_inputs
) {
  list(
    `daedalus_from_cellranger.cellranger_inputs` = cellranger_inputs,
    `daedalus_from_cellranger.resource_estimator_container` = container_image,
    `daedalus_from_cellranger.project_root` = daedalus_root,
    `daedalus_from_cellranger.downstream_container` = container_image,
    `daedalus_from_cellranger.notify_email` = notify_email,
    `daedalus_from_cellranger.run_upstream` = toggles$run_upstream,
    `daedalus_from_cellranger.run_integrative` = toggles$run_integrative,
    `daedalus_from_cellranger.run_cluster` = toggles$run_cluster,
    `daedalus_from_cellranger.run_contamination_removal` = toggles$run_contamination_removal,
    `daedalus_from_cellranger.run_cell_types` = toggles$run_cell_types,
    `daedalus_from_cellranger.run_clone_phylogeny` = toggles$run_clone_phylogeny,
    `daedalus_from_cellranger.run_de_go` = toggles$run_de_go,
    `daedalus_from_cellranger.run_rshiny` = toggles$run_rshiny,
    `daedalus_from_cellranger.run_project_updates` = toggles$run_project_updates
  )
}

main <- function() {
  args <- parse_args(commandArgs(trailingOnly = TRUE))
  daedalus_root <- normalizePath(args$daedalus_root, mustWork = TRUE)
  config_path <- file.path(daedalus_root, "project_parameters.Config.yaml")
  cfg <- read_yaml(config_path)
  paths <- resolve_project_paths(cfg, daedalus_root)

  metadata_path <- file.path(paths$metadata_dir, cfg$metadata_file %||% "project_metadata.tsv")
  toggles <- workflow_toggles(cfg)
  cellranger <- estimate_cells_from_cellranger(paths$data_dir)

  pending_cellranger <- isTRUE(args$allow_pending_cellranger) &&
    isTRUE(toggles$run_cellranger) &&
    !identical(cellranger$source, "cellranger_metrics")

  num_samples <- cfg$resource_profile$num_samples %||% count_metadata_samples(metadata_path)
  if (is.null(cfg$resource_profile$num_samples) && identical(cellranger$source, "cellranger_metrics")) {
    num_samples <- cellranger$num_samples
  }

  estimated_cells <- args$estimated_cells_per_sample
  total_cells_actual <- NULL
  cell_count_source <- "cli_override"

  if (is.null(estimated_cells)) {
    if (identical(cellranger$source, "cellranger_metrics")) {
      estimated_cells <- cellranger$estimated_cells_per_sample
      total_cells_actual <- cellranger$total_cells
      cell_count_source <- "cellranger_metrics"
    } else if (pending_cellranger) {
      estimated_cells <- as.integer(
        cfg$resource_profile$estimated_cells_per_sample %||% PLANNED_CELLS_PER_SAMPLE_DEFAULT
      )
      cell_count_source <- "pending_run_cellranger_yaml"
      warning(
        "Cell Ranger metrics not found yet; planning downstream resources from metadata (",
        num_samples, " samples, ", estimated_cells, " cells/sample). ",
        "Use --submit to align via workflow_profile.run_cellranger before Sprocket runs.",
        call. = FALSE
      )
    } else {
      stop(
        "Could not read Cell Ranger metrics under:\n  ", paths$data_dir, "\n",
        "Complete Cell Ranger first, set workflow_profile.run_cellranger: true and --submit, ",
        "or pass --estimated-cells-per-sample N to override.\n",
        "Expected: <data_dir>/<sample_id>/outs/metrics_summary.csv"
      )
    }
  }

  res <- compute_resources(
    as.integer(num_samples),
    as.integer(estimated_cells),
    total_cells_actual = total_cells_actual
  )
  res$cell_count_source <- cell_count_source
  if (identical(cellranger$source, "cellranger_metrics")) {
    res$cellranger_observed <- cellranger
    res$total_estimated_cells <- cellranger$total_cells
  }
  cellranger_inputs <- build_cellranger_inputs(
    paths$data_dir,
    cellranger,
    metadata_path = metadata_path,
    allow_pending = pending_cellranger
  )
  container_image <- sprocket_container_uri(paths$container_image, paths$daedalus_root)

  cat("Downstream resource estimate:", paths$root_dir, "\n")
  cat("  tier:", res$resource_tier, " samples:", res$num_samples,
      " cells/sample (", cell_count_source, "):", res$estimated_cells_per_sample,
      " total cells:", res$total_estimated_cells, "\n")
  if (identical(cellranger$source, "cellranger_metrics")) {
    cat("  Cell Ranger observed: total=", cellranger$total_cells,
        " mean/sample=", cellranger$estimated_cells_per_sample,
        " max/sample=", cellranger$estimated_cells_per_sample_max, "\n")
    for (nm in names(cellranger$per_sample)) {
      cat("    ", nm, ":", cellranger$per_sample[[nm]], "cells\n")
    }
  }
  print_workflow_profile_resources(toggles, res)

  if (isTRUE(args$update_yaml)) {
    cfg <- populate_project_paths(cfg, daedalus_root)
    cfg <- apply_resource_profile(cfg, res, cellranger)
    write_updated_yaml(
      cfg = cfg,
      master_path = config_path,
      yaml_output = args$yaml_output %||%
        file.path(paths$root_dir, "inputs", "project_parameters.generated.yaml"),
      yaml_in_place = isTRUE(args$yaml_in_place)
    )
  }

  notify_email <- cfg$CONTACT_EMAIL %||% "user.name@stjude.org"
  payload <- list(
    pending_cellranger = pending_cellranger,
    resource_estimate = res,
    sprocket_inputs = build_sprocket_inputs(
      paths$root_dir,
      container_image,
      notify_email,
      toggles,
      cellranger_inputs
    )
  )

  if (!is.null(args$output)) {
    if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Install jsonlite")
    dir.create(dirname(normalizePath(args$output, mustWork = FALSE)), recursive = TRUE, showWarnings = FALSE)
    jsonlite::write_json(payload, args$output, auto_unbox = TRUE, pretty = TRUE)
    cat("Wrote", args$output, "\n")

    sprocket_inputs_path <- file.path(dirname(args$output), "sprocket_inputs.json")
    jsonlite::write_json(
      payload$sprocket_inputs,
      sprocket_inputs_path,
      auto_unbox = TRUE,
      pretty = TRUE
    )
    cat("Wrote", sprocket_inputs_path, "\n")
  }
  invisible(payload)
}

if (sys.nframe() == 0L) main()
