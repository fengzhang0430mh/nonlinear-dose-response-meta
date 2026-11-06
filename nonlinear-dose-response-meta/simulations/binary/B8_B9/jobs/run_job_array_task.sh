#!/bin/bash
# ${PROJECT_ROOT}/jobs/run_job_array_task.sh

if [ "$#" -ne 1 ]; then
    echo "Usage: $0 <scenario_index>"
    exit 1
fi
SCENARIO_ID="$1"

# --- Source Configuration ---
# Determine the directory of this script to find the config file relative to it.
SCRIPT_DIR_TASK="$( cd "$( dirname "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )" # This is ${PROJECT_ROOT}/jobs
CONFIG_FILE_PATH="${SCRIPT_DIR_TASK%/jobs}/config/simulation_config.sh" # Go up one from /jobs then into /config

if [ ! -f "${CONFIG_FILE_PATH}" ]; then
    echo "ERROR: Configuration file not found at ${CONFIG_FILE_PATH}"
    exit 1
fi
source "${CONFIG_FILE_PATH}" # Exports PROJECT_ROOT, CSV_INTERMEDIATE_DIR_BASE, CT_FILENAME_PART, CE_FILENAME_PART, etc.

# --- LSF Environment & Logging ---
echo "================================================="
echo "LSB_JOBINDEX value from LSF: ${LSB_JOBINDEX}" # Debug: print the raw value
echo "ITERATIONS_PER_JOB_ARRAY_TASK from config: ${ITERATIONS_PER_JOB_ARRAY_TASK}" # Debug
echo "TOTAL_ITERATIONS_PER_SCENARIO from config: ${TOTAL_ITERATIONS_PER_SCENARIO}" # Debug
echo "C_T_ARG: ${C_T_ARG}, CT_FILENAME_PART: ${CT_FILENAME_PART}" # For verification
echo "C_E_ARG: ${C_E_ARG}, CE_FILENAME_PART: ${CE_FILENAME_PART}" # For verification
echo "================================================="

# --- Calculate Trial Block for this Task ---
TRIAL_BLOCK_START=$(( (LSB_JOBINDEX - 1) * ITERATIONS_PER_JOB_ARRAY_TASK + 1 ))
TRIAL_BLOCK_END=$(( LSB_JOBINDEX * ITERATIONS_PER_JOB_ARRAY_TASK ))

if (( TRIAL_BLOCK_END > TOTAL_ITERATIONS_PER_SCENARIO )); then
    TRIAL_BLOCK_END=${TOTAL_ITERATIONS_PER_SCENARIO}
fi

echo "Running trials for Scenario ${SCENARIO_ID}: ${TRIAL_BLOCK_START} to ${TRIAL_BLOCK_END}"

# --- Prepare Output Directory for this Scenario's intermediate CSVs ---
# CSV_INTERMEDIATE_DIR_BASE is from config (e.g., ${PROJECT_ROOT}/simulation_output/results_csv_intermediate)

# <<< MODIFICATION START >>>
# 1. Construct the parameter-specific part of the directory name, e.g., "CT80_CE95"
PARAMS_DIR_COMPONENT="CT${CT_FILENAME_PART}_CE${CE_FILENAME_PART}"

# 2. Construct the full scenario-specific directory name using the new component
#    e.g., "CT80_CE95_scenario_1"
SCENARIO_SPECIFIC_DIR_NAME="${PARAMS_DIR_COMPONENT}_scenario_${SCENARIO_ID}"

# 3. Form the full path using CSV_INTERMEDIATE_DIR_BASE
#    This will be like: ${PROJECT_ROOT}/simulation_output/results_csv_intermediate/CT80_CE95_scenario_1
SCENARIO_CSV_INTERMEDIATE_DIR="${CSV_INTERMEDIATE_DIR_BASE}/${SCENARIO_SPECIFIC_DIR_NAME}"
# <<< MODIFICATION END >>>

mkdir -p "${SCENARIO_CSV_INTERMEDIATE_DIR}" # Create the directory if it doesn't exist

echo "Intermediate CSV files will be saved in: ${SCENARIO_CSV_INTERMEDIATE_DIR}"
echo "-------------------------------------------------"

# --- Load R Module ---
module load "${R_MODULE_TO_LOAD}" || { echo "Failed to load R module: ${R_MODULE_TO_LOAD}"; exit 1; }

# --- Execute R Simulation Script ---
# SRC_DIR are from config (e.g., ${PROJECT_ROOT}/src)
R_SCRIPT_PATH="${SRC_DIR}/main.R"

echo "Executing Rscript: ${R_SCRIPT_PATH}"
Rscript "${R_SCRIPT_PATH}" \
  --sim             "${SCENARIO_ID}" \
  --trial_start     "${TRIAL_BLOCK_START}" \
  --trial_end       "${TRIAL_BLOCK_END}" \
  --output_dir      "${SCENARIO_CSV_INTERMEDIATE_DIR}" \
  --global_seed_offset "${GLOBAL_SEED_OFFSET}" \
  --total_iterations_per_scenario "${TOTAL_ITERATIONS_PER_SCENARIO}" \
  --C_T             "${C_T_ARG}" \
  --C_E             "${C_E_ARG}" 


R_EXIT_CODE=$? # Corrected: was R_EXIT_CODE=\$? which is assignment. Now it's just R_EXIT_CODE=$?
echo "-------------------------------------------------"
if [ ${R_EXIT_CODE} -ne 0 ]; then # Corrected: was if [ \${R_EXIT_CODE} ...
  echo "R script failed with exit code ${R_EXIT_CODE} for Scenario ${SCENARIO_ID}, Trials ${TRIAL_BLOCK_START}-${TRIAL_BLOCK_END}" # Corrected
  exit ${R_EXIT_CODE} # Corrected
fi

echo "R script finished successfully."
echo "End Date: $(date)" # Corrected: was \$(date)
echo "================================================="