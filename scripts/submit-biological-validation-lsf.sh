#!/usr/bin/env bash
# Submit post-Sprocket biological validation as its own LSF job with scaled resources
# from inputs/generated_downstream.json (resource_estimate.biological_validation_*).
#
# Usage:
#   bash scripts/submit-biological-validation-lsf.sh --daedalus-root PATH [--wait] [--dry-run]
#
# Requires: bsub, module load R (for reading JSON if jq is missing)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DAEDALUS_ROOT=""
WAIT=0
DRY_RUN=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --daedalus-root) DAEDALUS_ROOT="$2"; shift 2 ;;
    --wait) WAIT=1; shift ;;
    --dry-run) DRY_RUN=1; shift ;;
    -h|--help)
      sed -n '2,8p' "$0" | sed 's/^# \?//'
      exit 0
      ;;
    *) echo "Unknown option: $1" >&2; exit 1 ;;
  esac
done

if [[ -z "${DAEDALUS_ROOT}" ]]; then
  DAEDALUS_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
fi
DAEDALUS_ROOT="$(cd "${DAEDALUS_ROOT}" && pwd)"

GENERATED="${DAEDALUS_ROOT}/inputs/generated_downstream.json"
VALIDATION_JSON="${DAEDALUS_ROOT}/out/validation/biological_validation.json"
LSF_OUT="${DAEDALUS_ROOT}/out/validation/biological_validation.lsf.out"
LSF_ERR="${DAEDALUS_ROOT}/out/validation/biological_validation.lsf.err"

if [[ ! -f "${GENERATED}" ]]; then
  echo "ERROR: Missing ${GENERATED}; run resource estimation first." >&2
  exit 1
fi

read_validation_resources() {
  local json="$1"
  if command -v jq >/dev/null 2>&1; then
    jq -r '
      .resource_estimate.biological_validation_cpu,
      .resource_estimate.biological_validation_memory_gb
    ' "${json}" | tr '\n' ' '
    return 0
  fi
  Rscript --vanilla -e "
    if (!requireNamespace('jsonlite', quietly = TRUE)) stop('Install jsonlite')
    p <- jsonlite::fromJSON('${json}')
    r <- p\$resource_estimate
    cat(r\$biological_validation_cpu, r\$biological_validation_memory_gb, sep = '\n')
  " | tr '\n' ' '
}

RES_LINE="$(read_validation_resources "${GENERATED}")"
read -r VAL_CPU VAL_MEM_GB <<< "${RES_LINE}"
VAL_CPU="${VAL_CPU:-2}"
VAL_MEM_GB="${VAL_MEM_GB:-29}"

if [[ ! "${VAL_CPU}" =~ ^[0-9]+$ ]] || [[ ! "${VAL_MEM_GB}" =~ ^[0-9]+$ ]]; then
  echo "ERROR: Could not read biological_validation_cpu/memory from ${GENERATED}" >&2
  exit 1
fi

mkdir -p "${DAEDALUS_ROOT}/out/validation"

if type module >/dev/null 2>&1; then
  module load singularity 2>/dev/null || module load apptainer 2>/dev/null || true
fi

RUN_CMD="bash ${SCRIPT_DIR}/daedalus-apptainer-rscript.sh --daedalus-root ${DAEDALUS_ROOT} -- \
  ${SCRIPT_DIR}/daedalus_validate_outputs.R \
  --daedalus-root ${DAEDALUS_ROOT} \
  --json ${VALIDATION_JSON}"

if [[ "${DRY_RUN}" -eq 1 ]]; then
  echo "Dry run: would bsub biological validation (${VAL_CPU} cpu, ${VAL_MEM_GB} GB)"
  echo "  ${RUN_CMD}"
  exit 0
fi

if ! command -v bsub >/dev/null 2>&1; then
  echo "ERROR: bsub not found; run validation on an LSF submit host or inline without --wait." >&2
  exit 1
fi

VAL_MEM_MB=$((VAL_MEM_GB * 1024))

BSUB_OUT="$(bsub \
  -J daedalus-bio-validation \
  -q standard \
  -n "${VAL_CPU}" \
  -M "${VAL_MEM_MB}" \
  -R "rusage[mem=${VAL_MEM_MB}] span[hosts=1]" \
  -cwd "${DAEDALUS_ROOT}" \
  -oo "${LSF_OUT}" \
  -eo "${LSF_ERR}" \
  "${RUN_CMD}")"

JOB_ID="$(sed -n 's/.*Job <\([0-9]*\)>.*/\1/p' <<< "${BSUB_OUT}")"
if [[ -z "${JOB_ID}" ]]; then
  echo "ERROR: bsub did not return a job id. Output: ${BSUB_OUT}" >&2
  exit 1
fi

echo "Biological validation LSF job: ${JOB_ID} (${VAL_CPU} cpu, ${VAL_MEM_GB} GB)"
echo "BIOVALIDATION_JOB=${JOB_ID}"

if [[ "${WAIT}" -eq 0 ]]; then
  exit 0
fi

if ! bwait -w "done(${JOB_ID})"; then
  echo "Biological validation job ${JOB_ID} did not complete successfully" >&2
  echo "Check ${LSF_ERR}" >&2
  exit 1
fi

if grep -q "TERM_MEMLIMIT" "${LSF_ERR}" 2>/dev/null; then
  echo "Biological validation hit LSF memory limit; raise biological_validation_memory_gb in estimate-daedalus-downstream-resources.R" >&2
  exit 143
fi

if [[ ! -f "${VALIDATION_JSON}" ]]; then
  echo "ERROR: Validation finished but report not found: ${VALIDATION_JSON}" >&2
  echo "Check ${LSF_OUT} and ${LSF_ERR}" >&2
  exit 1
fi

VALIDATION_EXIT="$(Rscript --vanilla -e "
  if (!requireNamespace('jsonlite', quietly = TRUE)) quit(status = 2)
  p <- jsonlite::fromJSON('${VALIDATION_JSON}')
  errs <- p[['errors']]
  n <- if (is.null(errs)) 0L else length(errs)
  quit(status = if (n > 0L) 1L else 0L)
" || true)"
VALIDATION_EXIT="${VALIDATION_EXIT:-1}"
exit "${VALIDATION_EXIT}"