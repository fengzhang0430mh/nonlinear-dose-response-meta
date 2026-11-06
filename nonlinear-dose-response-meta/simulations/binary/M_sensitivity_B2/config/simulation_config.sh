# ${PROJECT_ROOT}/config/simulation_config.sh

# --- Project Paths ---
# Explicitly set PROJECT_ROOT based on your known structure
# This is more robust than trying to infer it dynamically in every script if LSF -cwd is used.
export PROJECT_ROOT="/path/to/M_sensitivity_B2" # YOUR PROJECT ROOT

# All other paths are derived from this fixed PROJECT_ROOT
export SRC_DIR="${PROJECT_ROOT}/src"
#export STAN_MODELS_DIR="${PROJECT_ROOT}/stan_models"
export JOBS_DIR="${PROJECT_ROOT}/jobs" # Directory containing submission and task scripts

export SIMULATION_OUTPUT_BASE="${PROJECT_ROOT}/simulation_output"
export LOG_DIR_BASE="${SIMULATION_OUTPUT_BASE}/logs"
export CSV_INTERMEDIATE_DIR_BASE="${SIMULATION_OUTPUT_BASE}/results_csv_intermediate"
export AGGREGATED_CSV_DIR="${SIMULATION_OUTPUT_BASE}/aggregated_results_csv"

# ... (Rest of the LSF and Simulation Parameters as before) ...
export LSF_QUEUE="short"
export LSF_WALLTIME="3:00"
export LSF_CORES_PER_TASK=40
export LSF_MEMORY_M_DIRECTIVE="64"
export LSF_MEMORY_RUSAGE="64"
export R_MODULE_TO_LOAD="R/4.4.1"

export TOTAL_SCENARIOS=3
export TOTAL_ITERATIONS_PER_SCENARIO=1000
export ITERATIONS_PER_JOB_ARRAY_TASK=50

export NUM_JOB_ARRAY_TASKS=$((TOTAL_ITERATIONS_PER_SCENARIO / ITERATIONS_PER_JOB_ARRAY_TASK))
if (( TOTAL_ITERATIONS_PER_SCENARIO % ITERATIONS_PER_JOB_ARRAY_TASK != 0 )); then
  echo "Warning: TOTAL_ITERATIONS_PER_SCENARIO is not perfectly divisible by ITERATIONS_PER_JOB_ARRAY_TASK."
  export NUM_JOB_ARRAY_TASKS=$((NUM_JOB_ARRAY_TASKS + 1))
fi


export C_T_ARG=0.80
export C_E_ARG=0.95

export GLOBAL_SEED_OFFSET=123

# Convert C_T_ARG (e.g., 0.80) to a string like "80"
# Convert C_E_ARG (e.g., 0.95) to a string like "95"
# Using bc for arithmetic and printf for formatting to integer string
export CT_FILENAME_PART=$(printf "%.0f" $(echo "${C_T_ARG} * 100" | bc))
export CE_FILENAME_PART=$(printf "%.0f" $(echo "${C_E_ARG} * 100" | bc))