# ${PROJECT_ROOT}/src/main.R

# --- source ---
path1 <- paste0(Sys.getenv("PROJECT_ROOT", unset = "."), "/")
source(paste0(path1,"Functions_TSIA_2.R"))
library(optparse)
# --- Argument Parsing ---
option_list <- list(
  make_option(c("--sim"), type = "integer", default = 1, help = "Simulation scenario index"),
  make_option(c("--trial_start"), type = "integer", default = 1, help = "Starting trial index (absolute) for this job"),
  make_option(c("--trial_end"), type = "integer", default = 500, help = "Ending trial index (absolute) for this job"),
  make_option(c("--C_T"), type = "double", default = 0.80, help = "Legacy parameter (unused)"),
  make_option(c("--C_E"), type = "double", default = 0.95, help = "Legacy parameter (unused)"),
  make_option(c("--output_dir"), type = "character", default = ".", help = "Directory to save intermediate CSV/RData results"),
  make_option(c("--global_seed_offset"), type="integer", default=123, help="Global base seed offset for reproducibility"),
  make_option(c("--total_iterations_per_scenario"), type="integer", default=1000, help="Total iterations planned for this scenario (for seed generation consistency)")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# Create output directory if it doesn't exist (though shell script should do this)
if (!dir.exists(opt$output_dir)) {
  dir.create(opt$output_dir, recursive = TRUE)
}

# --- Setup ---

# --- Define Simulation based on opt$sim ---

selected_scenario_params <- switch(
  as.character(opt$sim),
  "1" = list( # data
    xrange = 10,
    theta_true = c(10, 30, 15, 6,1), # True Slope = 15
    num_cp = 1,
    nstudies = 10,
    sample_size = 200,
    # model 
    para_initiate_config = list(min_ini = 5, max_ini = 25, 
                                slope_ini= 2,
                                ed50_ini = log(1),
                                sig_ini = 2),
    M_ch=c(100)
  ),
  
  "2" = list( # data
    xrange = 10,
    theta_true = c(10, 30, 15, 6,1), # True Slope = 15
    num_cp = 1,
    nstudies = 10,
    sample_size = 200,
    # model 
    para_initiate_config = list(min_ini = 5, max_ini = 25, 
                                slope_ini= 2,
                                ed50_ini = log(1),
                                sig_ini = 2),
    M_ch=c(500)
  ),
  
  "3" = list( # data
    xrange = 10,
    theta_true = c(10, 30, 15, 6,1), # True Slope = 15
    num_cp = 1,
    nstudies = 10,
    sample_size = 200,
    # model 
    para_initiate_config = list(min_ini = 5, max_ini = 25, 
                                slope_ini= 2,
                                ed50_ini = log(1),
                                sig_ini = 2),
    M_ch=c(1000)
  )

)

if (!is.null(selected_scenario_params)) {
  #data
  x_range<- selected_scenario_params$xrange
  theta_true<-selected_scenario_params$theta_true
  num_cp<-selected_scenario_params$num_cp
  nstudies<-selected_scenario_params$nstudies
  sample_size<-selected_scenario_params$sample_size
  # model 
  # --- Store the config list ---
  para_initiate_config <- selected_scenario_params$para_initiate_config
  M_ch<-selected_scenario_params$M_ch
  
  cat("Using simulation parameters for scenario:", opt$sim, "\n")
} else {
  defined_cases <- as.character(1:3)
  stop("Simulation scenario '", opt$sim, "' not defined. Available scenarios are: ",
       paste(defined_cases, collapse=", "))
}


# --- Parameters from Arguments ---
trial_start_idx <- opt$trial_start # This is the absolute start index for this job
trial_end_idx <- opt$trial_end     # This is the absolute end index for this job
global_seed_offset <- opt$global_seed_offset
total_iterations_per_scenario <- opt$total_iterations_per_scenario
ncores<-1
ncores2<-40
# --- Fixed Simulation Parameters ---

# data
cat("Generating", total_iterations_per_scenario, "datasets...\n")

# Run the estimation process for each of the 1000 datasets
#set.seed(opt$global_seed_offset)

outcomes_new = pbmclapply(matrix(seq(1, total_iterations_per_scenario, 1)), function(k){
  # Set seed *inside* the parallel loop
  set.seed(opt$global_seed_offset + k)
  DGP_complete(cp = num_cp, parameters = theta_true, func = four_para_logistic)
}, mc.cores = ncores)

# --- Main Simulation Function  ---

all_datasets<-outcomes_new

# The outer loop is parallelized across  simulations.
cat("Starting simulations for Scenario:", opt$sim, "from absolute trial index", opt$trial_start, "to", opt$trial_end, "\n")

result_with_time <- mclapply(opt$trial_start:opt$trial_end, function(sim_index) {

  # 1. Set a unique, reproducible seed for this *estimation* run.
  set.seed(opt$global_seed_offset + opt$total_iterations_per_scenario + sim_index)
  
  # 2. Generate random initial values *using the config*

  # 3. Create the final parameter vector for this run
  current_para_ini <- c(
    para_initiate_config$min_ini,  
    para_initiate_config$max_ini,  
    para_initiate_config$slope_ini, 
    para_initiate_config$ed50_ini,
    para_initiate_config$sig_ini      
  )
  # --- END UPDATE ---

  
  # Get the dataset for the current simulation
  current_data <- all_datasets[[sim_index]]
  
  # For this single dataset, run the estimation for the specified M_ch value
  result_for_one_dataset <- lapply(1:length(M_ch), function(m_index) {
    # Start timing this individual analysis
    start_time <- Sys.time()
    
    # Run estimation and catch numerical/optimization errors
    fit <- tryCatch(
      {
        alternating_theta_sigma_estimation(
          para_ini = current_para_ini,
          dataa = current_data,
          m = M_ch[m_index]
        )
      },
      error = function(e) {
        e
      }
    )
    
    # Individual analysis computation time in seconds
    computation_time <- as.numeric(
      difftime(Sys.time(), start_time, units = "secs")
    )
    
    # Record success/failure
    if (inherits(fit, "error")) {
      
      list(
        result = NULL,
        computation_time = computation_time,
        success = FALSE,
        error_message = conditionMessage(fit)
      )
      
    } else {
      
      list(
        result = fit,
        computation_time = computation_time,
        success = TRUE,
        error_message = NA_character_
      )
    }
    
    
    
    
  })
  
  return(result_for_one_dataset)
  
}, mc.cores = ncores2)

# Separate estimation results and computation times
result_whole <- lapply(
  result_with_time,
  function(x)  x[[1]]$result
)

computation_times <- sapply(
  result_with_time,
  function(x) x[[1]]$computation_time
)

# TRUE = estimation completed without an R error
# FALSE = estimation encountered an error
analysis_success <- sapply(
  result_with_time,
  function(x) x[[1]]$success
)

# Error message for each analysis
error_messages <- sapply(
  result_with_time,
  function(x) x[[1]]$error_message
)


# Add trial IDs

trial_ids <- opt$trial_start:opt$trial_end

names(computation_times) <- trial_ids
names(analysis_success) <- trial_ids
names(error_messages) <- trial_ids

failed_trials <- trial_ids[!analysis_success]


# Analysis status summary

cat("\n----------------------------------------\n")
cat("Analysis status summary\n")
cat("----------------------------------------\n")

cat(
  "Total attempted:",
  length(analysis_success),
  "\n"
)

cat(
  "Successful:",
  sum(analysis_success),
  "\n"
)

cat(
  "Failed:",
  sum(!analysis_success),
  "\n"
)

cat(
  "Success rate (%):",
  mean(analysis_success) * 100,
  "\n"
)

cat(
  "Failure rate (%):",
  mean(!analysis_success) * 100,
  "\n"
)


# Print failed trials and corresponding errors
if (any(!analysis_success)) {
  
  cat("\nFailed trial IDs:\n")
  print(failed_trials)
  
  cat("\nError messages for failed trials:\n")
  print(error_messages[!analysis_success])
}



# save this job

  output_filename <- file.path(opt$output_dir, 
                                   paste0("results_scen", opt$sim, 
                                          "_trials", opt$trial_start, "_", opt$trial_end, ".RData"))
  save(
    outcomes_new,
    result_whole,
    computation_times,
    analysis_success,
    error_messages,
    failed_trials,
    file = output_filename
  )
  
  cat("Results for Scenario", opt$sim, "trials", opt$trial_start, "-", opt$trial_end, 
      "saved to:", output_filename, "\n")

cat("Script finished for this job.\n")