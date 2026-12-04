#!/usr/bin/env bash
# Resolve YAML config (same precedence as scripts/daedalus_read_config.R).
#
# Usage from a module script under analyses/<module>/:
#   DAEDALUS_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
#   # shellcheck source=../../scripts/daedalus-read-config.sh
#   source "${DAEDALUS_ROOT}/scripts/daedalus-read-config.sh"
#   root_dir="$(daedalus_yaml_get root_dir)"

daedalus_resolve_root() {
  if [[ -n "${DAEDALUS_ROOT:-}" ]]; then
    echo "${DAEDALUS_ROOT}"
    return 0
  fi
  if [[ -n "${BASH_SOURCE[1]:-}" ]]; then
    cd "$(dirname "${BASH_SOURCE[1]}")/../.." && pwd
    return 0
  fi
  cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd
}

daedalus_config_file() {
  local daedalus_root
  daedalus_root="$(daedalus_resolve_root)"
  if [[ -n "${DAEDALUS_CONFIG_FILE:-}" ]]; then
    if [[ -f "${DAEDALUS_CONFIG_FILE}" ]]; then
      echo "${DAEDALUS_CONFIG_FILE}"
      return 0
    fi
    echo "DAEDALUS_CONFIG_FILE is set but not found: ${DAEDALUS_CONFIG_FILE}" >&2
    return 1
  fi
  if [[ -f "${daedalus_root}/project_parameters.Config.yaml" ]]; then
    echo "${daedalus_root}/project_parameters.Config.yaml"
  else
    echo "No daedalus config found under ${daedalus_root}" >&2
    return 1
  fi
}

daedalus_log_config_file() {
  echo "Using config: $(daedalus_config_file)"
}

_daedalus_yaml_r() {
  local daedalus_root rcode
  daedalus_root="$(daedalus_resolve_root)"
  rcode="$1"
  Rscript --vanilla -e "
    source('${daedalus_root}/scripts/daedalus_read_config.R')
    cfg <- daedalus_read_config('${daedalus_root}')
    ${rcode}
  "
}

# workflow_profile.run_* toggle (TRUE/FALSE).
daedalus_yaml_workflow_toggle() {
  local key="$1"
  _daedalus_yaml_r "
    wp <- cfg[['workflow_profile']]
    if (is.null(wp)) wp <- list()
    val <- wp[['${key}']]
    if (is.null(val)) {
      cat('FALSE')
    } else {
      cat(ifelse(isTRUE(val), 'TRUE', 'FALSE'))
    }
  "
}

# run_biological_validation only (no upstream/integrative/... Sprocket modules).
daedalus_validation_only_mode() {
  local val
  val="$(daedalus_yaml_workflow_toggle run_biological_validation)"
  [[ "${val}" == "TRUE" ]] || return 1
  daedalus_any_downstream_module_enabled && return 1
  return 0
}

# Any downstream module enabled for WDL/Sprocket (upstream onwards).
daedalus_any_downstream_module_enabled() {
  local key val
  for key in run_upstream run_integrative run_cluster run_contamination_removal \
             run_cell_types run_clone_phylogeny run_de_go run_rshiny run_project_updates; do
    val="$(daedalus_yaml_workflow_toggle "${key}")"
    if [[ "${val}" == "TRUE" ]]; then
      return 0
    fi
  done
  return 1
}

# Absolute path to resource_profile.container_image (default: <root>/rstudio_4.4.0_seurat_4.4.0_latest.sif).
# Prefers inputs/project_parameters.generated.yaml when present (same as validation / Sprocket inputs).
daedalus_container_image() {
  local daedalus_root
  daedalus_root="$(cd "$(daedalus_resolve_root)" && pwd)"
  _daedalus_yaml_r "
    daedalus_root <- '${daedalus_root}'
    default_sif <- file.path(daedalus_root, 'rstudio_4.4.0_seurat_4.4.0_latest.sif')
    generated <- file.path(daedalus_root, 'inputs', 'project_parameters.generated.yaml')
    master <- file.path(daedalus_root, 'project_parameters.Config.yaml')
    config_path <- if (file.exists(generated)) generated else master
    eff <- yaml::read_yaml(config_path)
    rp <- eff[['resource_profile']]
    img <- ''
    if (!is.null(rp) && !is.null(rp[['container_image']])) {
      img <- as.character(rp[['container_image']][[1L]])
    }
    resolve <- function(path) {
      if (!nzchar(path)) return('')
      if (!startsWith(path, '/')) {
        path <- file.path(daedalus_root, sub('^\\\\./', '', path))
      }
      normalizePath(path, winslash='/', mustWork=FALSE)
    }
    out <- resolve(img)
    if (!nzchar(out) || !file.exists(out)) {
      if (file.exists(default_sif)) {
        out <- normalizePath(default_sif, winslash='/', mustWork=TRUE)
      }
    }
    cat(out)
  "
}

# Print a top-level scalar value.
daedalus_yaml_get() {
  local key="$1"
  _daedalus_yaml_r "
    val <- cfg[['${key}']]
    if (is.null(val) || length(val) == 0L) quit(status=1)
    if (is.logical(val)) {
      cat(ifelse(val, 'TRUE', 'FALSE'))
    } else if (is.list(val)) {
      quit(status=1)
    } else {
      cat(as.character(val[[1L]]))
    }
  "
}

# Print one line per list element (skips null/empty entries).
daedalus_yaml_list() {
  local key="$1"
  _daedalus_yaml_r "
    val <- cfg[['${key}']]
    if (is.null(val)) quit(status=1)
    if (is.list(val) && !is.data.frame(val)) {
      for (x in val) {
        if (!is.null(x) && nzchar(as.character(x))) cat(x, '\n', sep='')
      }
    } else if (length(val) > 1L) {
      for (x in val) cat(x, '\n', sep='')
    } else if (!is.null(val) && nzchar(as.character(val))) {
      cat(val)
    }
  "
}

# Sample IDs from config \`sample\` list, or ID column of project_metadata.tsv.
daedalus_sample_ids() {
  local ids
  ids="$(daedalus_yaml_list sample 2>/dev/null || true)"
  if [[ -n "${ids}" ]]; then
    printf '%s\n' "${ids}"
    return 0
  fi

  local metadata_dir metadata_file tsv
  metadata_dir="$(daedalus_yaml_get metadata_dir)"
  metadata_file="$(daedalus_yaml_get metadata_file)"
  tsv="${metadata_dir}/${metadata_file}"
  if [[ ! -f "${tsv}" ]]; then
    echo "No sample list in config and metadata not found: ${tsv}" >&2
    return 1
  fi
  tail -n +2 "${tsv}" | cut -f1
}
