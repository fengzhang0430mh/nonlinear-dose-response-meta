# ${PROJECT_ROOT}/src/main.R

# --- source ---
path1 <- paste0(Sys.getenv("PROJECT_ROOT", unset = "."), "/")
source(paste0(path1,"Functions_TSIA_ORR.R"))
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
  "1" = list( # B1
    xrange = 1,
    theta_true = c(-1.3, 1.3, 10, 0.5), 
    num_cp = 2,
    nstudies = 20,
    sample_size = 200,
 
    para_initiate_config = list(min_ini = -1, max_ini = 1, 
                                slope_ini_range = c(5.0, 15.0),
                                ed50_ini_range = c(log(0.4), log(0.6))),
    M_ch=c(50)
  ),
  
  "2" = list( # B2
    xrange = 1,
    theta_true = c(-1.3, 1.3, 10, 0.5), 
    num_cp = 2,
    nstudies = 20,
    sample_size = 500,

    para_initiate_config = list(min_ini = -1, max_ini = 1, 
                                slope_ini_range = c(5.0, 15.0),
                                ed50_ini_range = c(log(0.4), log(0.6))),
    M_ch=c(50)
  ),
  
  "3" = list( # B3
    xrange = 1,
    theta_true = c(-1.3, 1.3, 10, 0.5), 
    num_cp = 2,
    nstudies = 20,
    sample_size = 1000,

    para_initiate_config = list(min_ini = -1, max_ini = 1, 
                                slope_ini_range = c(5.0, 15.0),
                                ed50_ini_range = c(log(0.4), log(0.6))),
    M_ch=c(50)
  ),
  

  
  "4" = list( # B4
    xrange = 1,
    theta_true = c(-1.3, 1.3, 10, 0.5), # 
    num_cp = 2,
    nstudies = 10,
    sample_size = 500,

    para_initiate_config = list(min_ini = -1, max_ini = 1, 
                                slope_ini_range = c(5.0, 15.0),
                                ed50_ini_range = c(log(0.4), log(0.6))),
    M_ch=c(50)
  ),
  
  "5" = list( # B5
    xrange = 1,
    theta_true = c(-1.3, 1.3, 10, 0.5), # True Slope = 10
    num_cp = 2,
    nstudies = 40,
    sample_size = 500,
    # model 
    para_initiate_config = list(min_ini = -1, max_ini = 1, 
                                slope_ini_range = c(5.0, 15.0),
                                ed50_ini_range = c(log(0.4), log(0.6))),
    M_ch=c(50)
  ),
  
  "6" = list( # B6
    xrange = 1,
    theta_true = c(-1.3, 1.3, 5, 0.5), 
    num_cp = 2,
    nstudies = 20,
    sample_size = 500,

    para_initiate_config = list(min_ini = -1, max_ini = 1, 
                                slope_ini_range = c(2.0, 8.0),
                                ed50_ini_range = c(log(0.4), log(0.6))),
    M_ch=c(50)
  ),
  

  
  "7" = list( # B7
    xrange = 1,
    theta_true = c(-1.3, 1.3, 15, 0.5), 
    num_cp = 2,
    nstudies = 20,
    sample_size = 500,
    # model 
    para_initiate_config = list(min_ini = -1, max_ini = 1, 
                                slope_ini_range = c(7.0, 23.0),
                                ed50_ini_range = c(log(0.4), log(0.6))),
    M_ch=c(50)
  )
)

if (!is.null(selected_scenario_params)) {
  #data
  xrange<- selected_scenario_params$xrange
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
  defined_cases <- as.character(1:7)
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
  AD_complete(sample_size, theta_true, x_range = xrange, ncp = num_cp, cp = NA, func = four_para_logistic, nstudies = nstudies)
}, mc.cores = ncores)


# --- Main Simulation Function  ---

all_datasets<-outcomes_new

# The outer loop is parallelized across the simulations.
cat("Starting simulations for Scenario:", opt$sim, "from absolute trial index", opt$trial_start, "to", opt$trial_end, "\n")

result_whole <- mclapply(opt$trial_start:opt$trial_end, function(sim_index) {

  # 1. Set a unique, reproducible seed for this *estimation* run.
  set.seed(opt$global_seed_offset + opt$total_iterations_per_scenario + sim_index)
  
  # 2. Generate random initial values *using the config*
  random_slope_start <- runif(1, 
                              min = para_initiate_config$slope_ini_range[1], 
                              max = para_initiate_config$slope_ini_range[2])
  
  random_ed50_start <- runif(1, 
                             min = para_initiate_config$ed50_ini_range[1], 
                             max = para_initiate_config$ed50_ini_range[2])
  
  

  # 3. Create the final parameter vector for this run
  current_para_ini <- c(
    para_initiate_config$min_ini,  
    para_initiate_config$max_ini,  
    random_slope_start,            
    random_ed50_start              
  )
  # --- END UPDATE ---

  


  # Get the dataset for the current simulation
  current_data <- all_datasets[[sim_index]]
  
  # For this single dataset, run the estimation for the 4 different M_ch values
  result_for_one_dataset <- lapply(1:length(M_ch), function(m_index) {
    AD_estimate(para_ini = current_para_ini, dataa = current_data, m = M_ch[m_index])
  })
  
  return(result_for_one_dataset)
  
}, mc.cores = ncores2)


# save this job

  output_filename <- file.path(opt$output_dir, 
                                   paste0("results_scen", opt$sim, 
                                          "_trials", opt$trial_start, "_", opt$trial_end, ".RData"))
  save(outcomes_new,result_whole, file =output_filename)
  
  cat("Results for Scenario", opt$sim, "trials", opt$trial_start, "-", opt$trial_end, 
      "saved to:", output_filename, "\n")

cat("Script finished for this job.\n")