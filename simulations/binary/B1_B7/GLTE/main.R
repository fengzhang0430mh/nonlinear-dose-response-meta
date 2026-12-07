
# --- source ---

path1 <- paste0(Sys.getenv("PROJECT_ROOT", unset = "."), "/GLTE/")
source(paste0(path1,"Functions_ORR.R"))
library(optparse)

# --- Argument Parsing ---
option_list <- list(
  make_option(c("--sim"), type = "integer", default = 1:7, help = "Simulation scenario index"),
  make_option(c("--trial_start"), type = "integer", default = 1, help = "Starting trial index (absolute) for this job"),
  make_option(c("--trial_end"), type = "integer", default = 1000, help = "Ending trial index (absolute) for this job"),
  make_option(c("--output_dir"), type = "character", default = getwd(), help = "Directory to save intermediate CSV/RData results"),
  make_option(c("--global_seed_offset"), type="integer", default=123, help="Global base seed offset for reproducibility"),
  make_option(c("--total_iterations_per_scenario"), type="integer", default=1000, help="Total iterations planned for this scenario (for seed generation consistency)")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)


# --- Standard Method --- 
AD_estimate_std_reparam <- function(para_ini, dataa,
                                    ed50_min = 0.01, ed50_max = 0.99) {
  
  LL4_logodds_reparam <- function(x, par, eps = 1e-8) {
    x <- pmax(x, eps)
    
    a        <- par[1]
    delta    <- par[2]
    slope    <- par[3]
    z        <- par[4]
    
    beta_min <- a
    beta_max <- a + exp(delta)
    ED50     <- plogis(z)
    
    beta_min + (beta_max - beta_min) / (1 + exp(slope * (log(x) - log(ED50))))
  }
  
  loglik <- function(par, data, p_eps = 1e-12) {
    eta <- LL4_logodds_reparam(data$assigned_val, par)
    p   <- plogis(eta)
    p   <- pmin(pmax(p, p_eps), 1 - p_eps)
    sum(dbinom(data$count, data$total, p, log = TRUE))
  }
  
  # Bounds for optim on (a, delta, slope, z)
  lower <- c(-5, -10, 0, qlogis(ed50_min))
  upper <- c( 5,  10,  Inf, qlogis(ed50_max))
  
  fit <- optim(
    par     = para_ini,
    fn      = loglik,
    data    = dataa,
    method  = "L-BFGS-B",
    lower   = lower,
    upper   = upper,
    control = list(factr = 1e7, fnscale = -1),
    hessian = TRUE
  )
  
  # Match AD_estimate_newstd behavior
  print(fit$par)
  
  # Back-transform to the "standard" parameter output:
  a     <- fit$par[1]
  delta <- fit$par[2]
  slope <- fit$par[3]
  z     <- fit$par[4]
  
  min_estimate   <- a
  max_estimate   <- a + exp(delta)
  slope_estimate <- slope
  ed50_estimate  <- plogis(z)
  
  # Same output format as AD_estimate_newstd:
  # list(c(min, max, slope, ed50), hessian, fit)
  return(list(
    c(min_estimate, max_estimate, slope_estimate, ed50_estimate),
    fit$hessian,
    fit
  ))
}

random_init_std <- function(
    a_range     = c(-2, 0),
    max_range   = c(0, 2),
    slope_range = c(0.5, 10),
    ed50_range  = c(0.05, 0.95)
) {
  # beta_min = a
  a <- runif(1, a_range[1], a_range[2])
  
  # beta_max > beta_min  → delta = log(beta_max - beta_min)
  beta_max <- runif(1,
                    max(a + 0.1, max_range[1]),
                    max_range[2])
  delta <- log(beta_max - a)
  
  # slope 
  slope <- runif(1, slope_range[1], slope_range[2])
  
  # ED50 on logit scale
  ed50 <- runif(1, ed50_range[1], ed50_range[2])
  z <- qlogis(ed50)
  
  c(a, delta, slope, z)
}


# Create output directory if it doesn't exist (though shell script should do this)
if (!dir.exists(opt$output_dir)) {
  dir.create(opt$output_dir, recursive = TRUE)
}

# --- Setup ---

# --- Define Simulation based on opt$sim ---
for (sim_id in opt$sim) {
  
  sim_chr <- as.character(sim_id)
selected_scenario_params <- switch(
  sim_chr ,

  "1" = list( # B1
    xrange = 1,
    theta_true = c(-1.3, 1.3, 10, 0.5), # True Slope = 5
    num_cp = 2,
    nstudies = 20,
    sample_size = 200,

    para_initiate_config = list(a.range= c(-2, 0), max.range   = c(0, 2), 
                                slope.range = c(5.0, 15.0), 
                                ed50.range = c(0.05, 0.95))
  ),
  
  "2" = list( # B2
    xrange = 1,
    theta_true = c(-1.3, 1.3, 10, 0.5),
    num_cp = 2,
    nstudies = 20,
    sample_size = 500,

    para_initiate_config = list(a.range= c(-2, 0), max.range   = c(0, 2), 
                                slope.range = c(5.0, 15.0), 
                                ed50.range = c(0.05, 0.95))
  ),
  
  "3" = list( # B3
    xrange = 1,
    theta_true = c(-1.3, 1.3, 10, 0.5),
    num_cp = 2,
    nstudies = 20,
    sample_size = 1000,

    para_initiate_config = list(a.range= c(-2, 0), max.range   = c(0, 2), 
                                slope.range = c(5.0, 10.0), 
                                ed50.range = c(0.05, 0.95))
  ),
  

  
  "4" = list( # B4
    xrange = 1,
    theta_true = c(-1.3, 1.3, 10, 0.5), 
    num_cp = 2,
    nstudies = 10,
    sample_size = 500,

    para_initiate_config = list(a.range= c(-2, 0), max.range   = c(0, 2), 
                                slope.range = c(5.0, 10.0), 
                                ed50.range = c(0.05, 0.95))
  ),
  
  "5" = list( # B5
    xrange = 1,
    theta_true = c(-1.3, 1.3, 10, 0.5), 
    num_cp = 2,
    nstudies = 40,
    sample_size = 500,

    para_initiate_config = list(a.range= c(-2, 0), max.range   = c(0, 2), 
                                slope.range = c(5.0, 15.0), 
                                ed50.range = c(0.05, 0.95))
  ),
  
  "6" = list( # data
    xrange = 1,
    theta_true = c(-1.3, 1.3, 5, 0.5), 
    num_cp = 2,
    nstudies = 20,
    sample_size = 500,
    # model 
    para_initiate_config = list(a.range= c(-2, 0), max.range   = c(0, 2), 
                                slope.range = c(2.0, 8.0), 
                                ed50.range = c(0.05, 0.95))
  ),
  
  "7" = list( # B7
    xrange = 1,
    theta_true = c(-1.3, 1.3, 15, 0.5), 
    num_cp = 2,
    nstudies = 20,
    sample_size = 500,
    # model 
    para_initiate_config = list(a.range= c(-2, 0), max.range   = c(0, 2), 
                                slope.range = c(7.0, 23.0), 
                                ed50.range = c(0.05, 0.95))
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

  cat("Using simulation parameters for scenario:", opt$sim, "\n")
} else {
  defined_cases <- as.character(1:7)
  stop("Simulation scenario '", opt$sim, "' not defined. Available scenarios are: ",
       paste(defined_cases, collapse=", "))
}


# --- Parameters from Arguments ---
global_seed_offset <- opt$global_seed_offset
total_iterations_per_scenario <- opt$total_iterations_per_scenario
ncores<-1
ncores2<-1
# --- Fixed Simulation Parameters ---

# data
cat("Generating", total_iterations_per_scenario, "datasets...\n")

# Run the estimation process for each of the 1000 datasets

outcomes_new = pbmclapply(matrix(seq(1, total_iterations_per_scenario, 1)), function(k){
  # Set seed *inside* the parallel loop
  set.seed(opt$global_seed_offset + k)
  AD_complete(sample_size, theta_true, x_range = xrange, ncp = num_cp, cp = NA, func = four_para_logistic, nstudies = nstudies)
}, mc.cores = ncores)

# --- Main Simulation Function  ---

all_datasets<-outcomes_new

# The outer loop is parallelized across the simulations.

cat("Starting simulations for Scenario:", sim_id, "from absolute trial index", opt$trial_start, "to", opt$trial_end, "\n")

result_whole <- mclapply(opt$trial_start:opt$trial_end, function(sim_index) {
  
  # 1. Set a unique, reproducible seed for this *estimation* run.
  set.seed(opt$global_seed_offset + opt$total_iterations_per_scenario + sim_index)
  
  
  
  # 2. Create the final parameter vector for this run
  current_para_ini <- random_init_std(
    a_range     = para_initiate_config$a.range,
    max_range   = para_initiate_config$max.range,
    slope_range = para_initiate_config$slope.range,
    ed50_range  = para_initiate_config$ed50.range
  )
  # --- END UPDATE ---
  
  # Get the dataset for the current simulation
  current_data <- all_datasets[[sim_index]]
  
  # For this single dataset, run the estimation 
  result_for_one_dataset <- AD_estimate_std_reparam(para_ini = current_para_ini, dataa = current_data)

  return(result_for_one_dataset)
  
}, mc.cores = ncores2)


# --- Save results per scenario ---
out_dir_scen <- file.path(opt$output_dir, paste0("scenario", sim_id))
if (!dir.exists(out_dir_scen)) dir.create(out_dir_scen, recursive = TRUE)

output_filename <- file.path(
  out_dir_scen,
  paste0("results_scen", sim_id, "_trials", opt$trial_start, "_", opt$trial_end, ".RData")
)

save(outcomes_new, result_whole, file = output_filename)

cat("Saved:", output_filename, "\n")
}

cat("\nAll requested scenarios finished.\n")
