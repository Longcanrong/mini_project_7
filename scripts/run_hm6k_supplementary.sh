#!/usr/bin/env bash
set -u
set -o pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
if [[ "$(basename "${ROOT_DIR}")" == "Code_and_documentation" ]]; then
  ROOT_DIR="$(cd "${ROOT_DIR}/.." && pwd)"
fi
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOG_DIR="${ROOT_DIR}/logs"
mkdir -p "${LOG_DIR}"
LOG_FILE="${LOG_DIR}/hm6k_supplementary_pipeline.log"
: > "${LOG_FILE}"

R_BIN="/Users/Zhuanz/miniconda3/envs/doublet_r/bin/Rscript"
PY_BIN="/Users/Zhuanz/miniconda3/envs/doublet_py/bin/python"

run_step() {
  local name="$1"
  local cmd="$2"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] START ${name}" | tee -a "${LOG_FILE}"
  if eval "${cmd}" >> "${LOG_FILE}" 2>&1; then
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] SUCCESS ${name}" | tee -a "${LOG_FILE}"
  else
    local code=$?
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] FAILED ${name} exit_code=${code}" | tee -a "${LOG_FILE}"
    exit "${code}"
  fi
}

run_step "hm6k_prepare_qc_scdblfinder_doubletfinder" "\"${R_BIN}\" \"${SCRIPT_DIR}/10_hm6k_prepare_qc_scdblfinder_doubletfinder.R\""
run_step "hm6k_scrublet" "MPLCONFIGDIR=\"${LOG_DIR}/matplotlib\" \"${PY_BIN}\" \"${SCRIPT_DIR}/10_hm6k_run_scrublet.py\""
run_step "hm6k_benchmark_compare" "\"${R_BIN}\" \"${SCRIPT_DIR}/10_hm6k_benchmark_compare.R\""
echo "[$(date '+%Y-%m-%d %H:%M:%S')] hm-6k supplementary pipeline finished" | tee -a "${LOG_FILE}"
