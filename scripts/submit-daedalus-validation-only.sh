#!/usr/bin/env bash
# LSF wrapper for validation-only (no Sprocket). Uses biological_validation_* from
# inputs/generated_downstream.json (run estimate dry-run first if missing).
#
# Usage:
#   bash scripts/submit-daedalus-validation-only.sh [--refresh-estimate]

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DAEDALUS_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
REFRESH=0
BSUB_EXTRA=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --daedalus-root) DAEDALUS_ROOT="$2"; shift 2 ;;
    --refresh-estimate) REFRESH=1; shift ;;
    -h|--help)
      sed -n '2,8p' "$0" | sed 's/^# \?//'
      exit 0
      ;;
    *)
      BSUB_EXTRA+=("$1")
      shift
      ;;
  esac
done

DAEDALUS_ROOT="$(cd "${DAEDALUS_ROOT}" && pwd)"
GENERATED="${DAEDALUS_ROOT}/inputs/generated_downstream.json"

if [[ "${REFRESH}" -eq 1 ]]; then
  module load R 2>/dev/null || true
  bash "${DAEDALUS_ROOT}/launch-daedalus-downstream.sh" --validation-only
fi

DEFAULT_MEM_GB=29
MEM_GB="${DEFAULT_MEM_GB}"
if [[ -f "${GENERATED}" ]] && command -v Rscript >/dev/null 2>&1; then
  MEM_GB="$(Rscript --vanilla -e "
    if (!requireNamespace('jsonlite', quietly = TRUE)) quit(save = 'no', status = 1)
    p <- jsonlite::fromJSON('${GENERATED}')
    cat(as.integer(p\$resource_estimate\$biological_validation_memory_gb))
  " 2>/dev/null || true)"
  MEM_GB="${MEM_GB:-${DEFAULT_MEM_GB}}"
fi

MEM_MB=$((MEM_GB * 1024))
CPU=2
if [[ -f "${GENERATED}" ]] && command -v Rscript >/dev/null 2>&1; then
  CPU="$(Rscript --vanilla -e "
    p <- jsonlite::fromJSON('${GENERATED}')
    cat(as.integer(p\$resource_estimate\$biological_validation_cpu))
  " 2>/dev/null || true)"
  CPU="${CPU:-2}"
fi

RUN_CMD="bash ${DAEDALUS_ROOT}/launch-daedalus-downstream.sh --validation-only --submit"

cd "${DAEDALUS_ROOT}"

BSUB_OUT="$(bsub \
  "${BSUB_EXTRA[@]}" \
  -J daedalus-validation-only \
  -q standard \
  -n "${CPU}" \
  -W 8:00 \
  -M "${MEM_MB}" \
  -R "rusage[mem=${MEM_MB}] span[hosts=1]" \
  -cwd "${DAEDALUS_ROOT}" \
  -oo daedalus-validation-only.log \
  -eo daedalus-validation-only.err \
  "${RUN_CMD}")"

echo "${BSUB_OUT}"
echo "Validation-only LSF memory: ${MEM_GB} GB (${MEM_MB} MB); ${CPU} cpu"
echo "Monitor: tail -f ${DAEDALUS_ROOT}/daedalus-validation-only.log"