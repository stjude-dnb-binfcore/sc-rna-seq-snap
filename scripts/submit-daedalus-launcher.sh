#!/usr/bin/env bash
# Submit scripts/submit-daedalus-launcher.lsf with HPCF-compatible LSF memory (MB + -M).
#
# Plain `bsub scripts/submit-daedalus-launcher.lsf` may ignore #BSUB rusage[mem=*GB] and
# default to 2.5 GB on hpcf_research_cluster.
#
# Usage (from project root):
#   module load sprocket R singularity
#   bash scripts/submit-daedalus-launcher.sh
#   bash scripts/submit-daedalus-launcher.sh --refresh-estimate   # dry-run estimator first

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DAEDALUS_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
LSF_SCRIPT="${SCRIPT_DIR}/submit-daedalus-launcher.lsf"
GENERATED="${DAEDALUS_ROOT}/inputs/generated_downstream.json"
REFRESH=0
BSUB_EXTRA=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --daedalus-root) DAEDALUS_ROOT="$2"; shift 2 ;;
    --refresh-estimate) REFRESH=1; shift ;;
    -h|--help)
      sed -n '2,12p' "$0" | sed 's/^# \?//'
      exit 0
      ;;
    *)
      BSUB_EXTRA+=("$1")
      shift
      ;;
  esac
done

DAEDALUS_ROOT="$(cd "${DAEDALUS_ROOT}" && pwd)"
LSF_SCRIPT="${DAEDALUS_ROOT}/scripts/submit-daedalus-launcher.lsf"
GENERATED="${DAEDALUS_ROOT}/inputs/generated_downstream.json"

if [[ ! -f "${LSF_SCRIPT}" ]]; then
  echo "ERROR: Missing ${LSF_SCRIPT}" >&2
  exit 1
fi

if ! command -v bsub >/dev/null 2>&1; then
  echo "ERROR: bsub not found; run on an LSF submit host." >&2
  exit 1
fi

if [[ "${REFRESH}" -eq 1 ]]; then
  if ! command -v Rscript >/dev/null 2>&1; then
    echo "ERROR: Rscript required for --refresh-estimate (module load R)" >&2
    exit 1
  fi
  bash "${DAEDALUS_ROOT}/launch-daedalus-downstream.sh" || true
fi

DEFAULT_LAUNCHER_GB=10
LAUNCHER_MEM_GB="${DEFAULT_LAUNCHER_GB}"
if [[ -f "${GENERATED}" ]] && command -v Rscript >/dev/null 2>&1; then
  LAUNCHER_MEM_GB="$(Rscript --vanilla -e "
    if (!requireNamespace('jsonlite', quietly = TRUE)) quit(save = 'no', status = 1)
    p <- jsonlite::fromJSON('${GENERATED}')
    val <- p\$resource_estimate\$launcher_memory_gb
    if (is.null(val) || is.na(val)) quit(save = 'no', status = 1)
    cat(as.integer(val))
  " 2>/dev/null || true)"
  LAUNCHER_MEM_GB="${LAUNCHER_MEM_GB:-${DEFAULT_LAUNCHER_GB}}"
fi

if [[ ! "${LAUNCHER_MEM_GB}" =~ ^[0-9]+$ ]] || [[ "${LAUNCHER_MEM_GB}" -lt 4 ]]; then
  LAUNCHER_MEM_GB="${DEFAULT_LAUNCHER_GB}"
fi

MEM_MB=$((LAUNCHER_MEM_GB * 1024))

cd "${DAEDALUS_ROOT}"

BSUB_OUT="$(bsub \
  "${BSUB_EXTRA[@]}" \
  -J daedalus-launcher \
  -q standard \
  -n 1 \
  -W 72:00 \
  -M "${MEM_MB}" \
  -R "rusage[mem=${MEM_MB}] span[hosts=1]" \
  -cwd "${DAEDALUS_ROOT}" \
  -oo daedalus-launch.log \
  -eo daedalus-launch.err \
  "${LSF_SCRIPT}")"

echo "${BSUB_OUT}"
echo "Launcher LSF memory: ${LAUNCHER_MEM_GB} GB (${MEM_MB} MB requested via -M and rusage)"
echo "Monitor: bjobs -J daedalus-launcher && tail -f ${DAEDALUS_ROOT}/daedalus-launch.log"