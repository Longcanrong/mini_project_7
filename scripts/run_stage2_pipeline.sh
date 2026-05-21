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
PIPELINE_LOG="${LOG_DIR}/stage2_pipeline.log"
: > "${PIPELINE_LOG}"

R_BIN="/Users/Zhuanz/miniconda3/envs/doublet_r/bin/Rscript"
PY_BIN="/Users/Zhuanz/miniconda3/envs/doublet_py/bin/python"

run_step() {
  local name="$1"
  local cmd="$2"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] START ${name}" | tee -a "${PIPELINE_LOG}"
  if eval "${cmd}" >> "${PIPELINE_LOG}" 2>&1; then
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] SUCCESS ${name}" | tee -a "${PIPELINE_LOG}"
  else
    local code=$?
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] FAILED ${name} exit_code=${code}" | tee -a "${PIPELINE_LOG}"
  fi
}

run_step "02_prepare_pbmc_ch_data" "\"${R_BIN}\" \"${SCRIPT_DIR}/02_prepare_pbmc_ch_data.R\""
run_step "03_qc_umap_clustering" "\"${R_BIN}\" \"${SCRIPT_DIR}/03_qc_umap_clustering.R\""
run_step "04_run_scrublet" "MPLCONFIGDIR=\"${LOG_DIR}/matplotlib\" \"${PY_BIN}\" \"${SCRIPT_DIR}/04_run_scrublet.py\""
run_step "05_run_scdblfinder" "\"${R_BIN}\" \"${SCRIPT_DIR}/05_run_scdblfinder.R\""
run_step "06_run_doubletfinder" "\"${R_BIN}\" \"${SCRIPT_DIR}/06_run_doubletfinder.R\""
run_step "07_benchmark_methods" "\"${R_BIN}\" \"${SCRIPT_DIR}/07_benchmark_methods.R\""
run_step "08_downstream_before_after" "\"${R_BIN}\" \"${SCRIPT_DIR}/08_downstream_before_after.R\""

echo "[$(date '+%Y-%m-%d %H:%M:%S')] Stage 2 pipeline finished. See ${PIPELINE_LOG}" | tee -a "${PIPELINE_LOG}"
