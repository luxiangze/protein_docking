#!/usr/bin/env bash
# Historical 3x3 docking driver (lives in scripts/). Canonical Vina knobs: config/vina.yml.
# Sequential docking driver for the remaining receptor/library combinations.
# Already completed: obp1 x coconut, obp1 x supernatural3.
# This script runs: SAP1/SAP2 x coconut/supernatural3/zinc22, plus OBP1 x zinc22.

set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
INPUT_DIR="${PROJECT_DIR}/data/interim/easydock_input"
INTERIM_DIR="${PROJECT_DIR}/data/interim"
PROCESSED_DIR="${PROJECT_DIR}/data/processed"
RUN_DATE="20260807"
CONCURRENCY="190"

SAP1_PDBQT="${INTERIM_DIR}/sap1_docking_20260622/sap1.pdbqt"
SAP1_GRID="${INTERIM_DIR}/sap1_docking_20260622/sap1_pocket_grid.txt"
SAP2_PDBQT="${INTERIM_DIR}/sap2_docking_20260623/sap2.pdbqt"
SAP2_GRID="${INTERIM_DIR}/sap2_docking_20260623/sap2_pocket_grid.txt"
OBP1_PDBQT="${INTERIM_DIR}/obp1_docking_20260623/obp1.pdbqt"
OBP1_GRID="${INTERIM_DIR}/obp1_docking_20260623/obp1_pocket_grid.txt"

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

log "Beginning 3x3 screen (remaining combinations)"

# SAP1 / SAP2 against coconut and supernatural3 (inputs already ready)
run_dock "sap1" "supernatural3" "${INPUT_DIR}/supernatural3_compounds.smi" "${SAP1_PDBQT}" "${SAP1_GRID}"
run_dock "sap2" "supernatural3" "${INPUT_DIR}/supernatural3_compounds.smi" "${SAP2_PDBQT}" "${SAP2_GRID}"
run_dock "sap1" "coconut" "${INPUT_DIR}/coconut_compounds.smi" "${SAP1_PDBQT}" "${SAP1_GRID}"
run_dock "sap2" "coconut" "${INPUT_DIR}/coconut_compounds.smi" "${SAP2_PDBQT}" "${SAP2_GRID}"

# ZINC22 input must be ready before these jobs start
ZINC22_SMI="${INPUT_DIR}/zinc22_compounds.smi"
if [[ ! -f "${ZINC22_SMI}" ]]; then
    log "ERROR: ZINC22 SMILES not found at ${ZINC22_SMI}; aborting before ZINC22 jobs"
    exit 1
fi

run_dock "obp1" "zinc22" "${ZINC22_SMI}" "${OBP1_PDBQT}" "${OBP1_GRID}"
run_dock "sap1" "zinc22" "${ZINC22_SMI}" "${SAP1_PDBQT}" "${SAP1_GRID}"
run_dock "sap2" "zinc22" "${ZINC22_SMI}" "${SAP2_PDBQT}" "${SAP2_GRID}"

log "All 3x3 screens completed"
