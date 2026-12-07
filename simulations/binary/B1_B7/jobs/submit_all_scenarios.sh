#!/bin/bash
# ${PROJECT_ROOT}/jobs/submit_all_scenarios.sh

SCRIPT_DIR_MASTER="$( cd "$( dirname "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )"
CONFIG_FILE="${SCRIPT_DIR_MASTER%/jobs}/config/simulation_config.sh"

if [ ! -f "${CONFIG_FILE}" ]; then
    echo "ERROR: Configuration file not found at ${CONFIG_FILE}"
    exit 1
fi
source "${CONFIG_FILE}" # Source config first to get TOTAL_SCENARIOS, CT_FILENAME_PART, CE_FILENAME_PART

# --- Argument Parsing for Scenario Range ---
# Default to all scenarios
SCENARIO_START_IDX=1
SCENARIO_END_IDX=${TOTAL_SCENARIOS}

if [ "$#" -eq 1 ]; then
    # One argument: run only this specific scenario
    SCENARIO_START_IDX=$1
    SCENARIO_END_IDX=$1
    echo "INFO: Running specific scenario: ${SCENARIO_START_IDX}"
elif [ "$#" -eq 2 ]; then
    # Two arguments: run this range
    SCENARIO_START_IDX=$1
    SCENARIO_END_IDX=$2
    echo "INFO: Running scenarios from ${SCENARIO_START_IDX} to ${SCENARIO_END_IDX}"
elif [ "$#" -gt 2 ]; then
    echo "ERROR: Too many arguments."
    echo "Usage: $0 [single_scenario_id]"
    echo "   or: $0 [start_scenario_id end_scenario_id]"
    echo "   or: $0 (to run all scenarios: 1-${TOTAL_SCENARIOS})"
    exit 1
else
    echo "INFO: No scenario range specified. Running all scenarios: 1 to ${TOTAL_SCENARIOS}"
fi

# --- Validate Scenario Indices ---
if ! [[ "${SCENARIO_START_IDX}" =~ ^[0-9]+$ ]] || \
   ! [[ "${SCENARIO_END_IDX}" =~ ^[0-9]+$ ]]; then
    echo "ERROR: Scenario indices must be positive integers."
    exit 1
fi

if (( SCENARIO_START_IDX < 1 )) || \
   (( SCENARIO_END_IDX > TOTAL_SCENARIOS )) || \
   (( SCENARIO_START_IDX > SCENARIO_END_IDX )); then
    echo "ERROR: Invalid scenario range (${SCENARIO_START_IDX}-${SCENARIO_END_IDX})."
    echo "Ensure START_SCENARIO >= 1, END_SCENARIO <= ${TOTAL_SCENARIOS}, and START_SCENARIO <= END_SCENARIO."
    exit 1
fi

# --- Main Script Logic ---
mkdir -p "${LOG_DIR_BASE}" # Base log directory
mkdir -p "${CSV_INTERMEDIATE_DIR_BASE}" # For intermediate CSVs
mkdir -p "${AGGREGATED_CSV_DIR}"     # For final aggregated CSVs

echo "Master Submission Script Started for scenarios ${SCENARIO_START_IDX} to ${SCENARIO_END_IDX}"
# <<< ADD THIS LINE FOR VERIFICATION >>>
echo "Using parameter tag for directories: CT${CT_FILENAME_PART}_CE${CE_FILENAME_PART}"
# ... (other echo statements as before) ...
echo "------------------------------------------------------------"

# <<< ADD THIS LINE: Define the parameter component for directory names >>>
PARAMS_DIR_COMPONENT="CT${CT_FILENAME_PART}_CE${CE_FILENAME_PART}"

for (( scen_idx=${SCENARIO_START_IDX}; scen_idx<=${SCENARIO_END_IDX}; scen_idx++ )); do

  # <<< MODIFICATION 1: Adjust JOB_ARRAY_NAME (Optional, but good for consistency) >>>
  # Original: JOB_ARRAY_NAME="DF_Scen${scen_idx}"
  JOB_ARRAY_NAME="${PARAMS_DIR_COMPONENT}_Scen${scen_idx}" # e.g., CT80_CE95_Scen1

  # <<< MODIFICATION 2: Adjust SCENARIO_LOG_DIR >>>
  # Original: SCENARIO_LOG_DIR="${LOG_DIR_BASE}/scenario_${scen_idx}"
  SCENARIO_SPECIFIC_LOG_DIR_NAME="${PARAMS_DIR_COMPONENT}_scenario_${scen_idx}" # e.g., CT80_CE95_scenario_1
  SCENARIO_LOG_DIR="${LOG_DIR_BASE}/${SCENARIO_SPECIFIC_LOG_DIR_NAME}"
  # <<< END MODIFICATIONS FOR LOG DIR >>>

  mkdir -p "${SCENARIO_LOG_DIR}" # This creates the new, more specific directory

  # LSF output/error logs are per array member
  LSF_OUT_FILE="${SCENARIO_LOG_DIR}/${JOB_ARRAY_NAME}_%J_%I.out" # LSF format
  LSF_ERR_FILE="${SCENARIO_LOG_DIR}/${JOB_ARRAY_NAME}_%J_%I.err" # LSF format

  JOB_TASK_SCRIPT="${JOBS_DIR}/run_job_array_task.sh"
  if [ ! -x "${JOB_TASK_SCRIPT}" ]; then
      echo "ERROR: Job task script ${JOB_TASK_SCRIPT} is not executable or not found."
      echo "Skipping Scenario ${scen_idx} due to missing/non-executable task script."
      continue
  fi

  echo "Submitting LSF Job Array for Scenario ${scen_idx}..."
  echo "  Job Name: ${JOB_ARRAY_NAME}[1-${NUM_JOB_ARRAY_TASKS}]" # LSF format
  echo "  Output Log Dir: ${SCENARIO_LOG_DIR}" # MODIFIED: Show the new LSF log directory
  echo "  Error Log Dir:  ${SCENARIO_LOG_DIR}" # MODIFIED: Show the new LSF log directory
  echo "  Working Directory (CWD): ${PROJECT_ROOT}" # Set by -cwd

  # Using your LSF template directives
  bsub \
    -J "${JOB_ARRAY_NAME}[1-${NUM_JOB_ARRAY_TASKS}]" \
    -q "${LSF_QUEUE}" \
    -W "${LSF_WALLTIME}" \
    -n "${LSF_CORES_PER_TASK}" \
    -M "${LSF_MEMORY_M_DIRECTIVE}" \
    -R "rusage[mem=${LSF_MEMORY_RUSAGE}]" \
    -o "${LSF_OUT_FILE}" \
    -e "${LSF_ERR_FILE}" \
    -cwd "${PROJECT_ROOT}" \
    "${JOB_TASK_SCRIPT}" "${scen_idx}"

  BSUB_EXIT_CODE=$?
  if [ ${BSUB_EXIT_CODE} -ne 0 ]; then
    echo "  ERROR: bsub command failed for Scenario ${scen_idx} with exit code ${BSUB_EXIT_CODE}"
  else
    echo "  Successfully submitted."
  fi
  echo "----------------------------------------"
done

echo "All specified scenario job arrays (${SCENARIO_START_IDX} to ${SCENARIO_END_IDX}) submitted."
echo "Monitor using 'bjobs'."
# <<< MODIFIED: Update guidance message >>>
echo "LSF Logs will be in subdirectories under ${LOG_DIR_BASE} (e.g., CT..._CE..._scenario_X)."
echo "Intermediate CSVs will be in subdirectories under ${CSV_INTERMEDIATE_DIR_BASE} (e.g., CT..._CE..._scenario_X)."