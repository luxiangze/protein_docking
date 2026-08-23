#!/usr/bin/env bash
# Historical ZINC22 resume driver (lives in scripts/). Canonical Vina knobs: config/vina.yml.
# Resume the 3x3 driver from the three remaining ZINC22 jobs.
# Assumes obp1/sap1/sap2 x coconut/supernatural3 are already done.

set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
INPUT_DIR="${PROJECT_DIR}/data/interim/easydock_input"
INTERIM_DIR="${PROJECT_DIR}/data/interim"
PROCESSED_DIR="${PROJECT_DIR}/data/processed"
RUN_DATE="20260807"
CONCURRENCY="190"

OBP1_PDBQT="${INTERIM_DIR}/obp1_docking_20260623/obp1.pdbqt"
OBP1_GRID="${INTERIM_DIR}/obp1_docking_20260623/obp1_pocket_grid.txt"
SAP1_PDBQT="${INTERIM_DIR}/sap1_docking_20260622/sap1.pdbqt"
SAP1_GRID="${INTERIM_DIR}/sap1_docking_20260622/sap1_pocket_grid.txt"
SAP2_PDBQT="${INTERIM_DIR}/sap2_docking_20260623/sap2.pdbqt"
SAP2_GRID="${INTERIM_DIR}/sap2_docking_20260623/sap2_pocket_grid.txt"

log() {
    echo "=== [$(date)] $* ===" | tee -a /tmp/screen_3x3_driver.log
}

run_dock() {
    local receptor="$1"
    local library="$2"
    local smi_file="$3"
    local pdbqt_file="$4"
    local grid_file="$5"

    local run_name="${receptor}_${library}_docking_${RUN_DATE}"
    local out_dir="${PROCESSED_DIR}/${run_name}"
    local cfg_dir="${INTERIM_DIR}/${run_name}"
    local db_path="${out_dir}/${receptor}_${library}.db"
    local config_path="${cfg_dir}/vinagpu_config.yml"

    # Skip if this job is already fully completed.
    if [[ -f "${db_path}" && -f "${out_dir}/${receptor}_${library}.sdf" ]]; then
        local docked
        docked=$(sqlite3 "${db_path}" "SELECT COUNT(*) FROM mols WHERE docking_score IS NOT NULL" 2>/dev/null || echo 0)
        if [[ "${docked}" -gt 0 ]]; then
            log "Skipping ${library} vs ${receptor}: already completed (${docked} docked)"
            return
        fi
    fi

    rm -f "${db_path}"
    mkdir -p "${out_dir}" "${cfg_dir}"

    cat > "${config_path}" <<EOF
script_file: ${PROJECT_DIR}/sifs/vinagpu.sif
init_server:
  protein: ${pdbqt_file}
  protein_setup: ${grid_file}
  program: vina
  exhaustiveness: 8
  n_poses: 9
  seed: 0
  cpu: 1
EOF

    log "Starting ${library} vs ${receptor}"
    mamba run -n easydock easydock \
        -i "${smi_file}" \
        -o "${db_path}" \
        --program server \
        --config "${config_path}" \
        --protonation molgpka \
        -c "${CONCURRENCY}" \
        --sdf
    log "Finished ${library} vs ${receptor}"
}

log "Resuming 3x3 screen from ZINC22 jobs"

ZINC22_SMI="${INPUT_DIR}/zinc22_compounds.smi"
if [[ ! -f "${ZINC22_SMI}" ]]; then
    log "ERROR: ZINC22 SMILES not found at ${ZINC22_SMI}"
    exit 1
fi

run_dock "obp1" "zinc22" "${ZINC22_SMI}" "${OBP1_PDBQT}" "${OBP1_GRID}"
run_dock "sap1" "zinc22" "${ZINC22_SMI}" "${SAP1_PDBQT}" "${SAP1_GRID}"
run_dock "sap2" "zinc22" "${ZINC22_SMI}" "${SAP2_PDBQT}" "${SAP2_GRID}"

log "All 3x3 screens completed"
