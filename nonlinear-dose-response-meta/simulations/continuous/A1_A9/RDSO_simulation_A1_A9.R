# RDSO simulation implementation: Scenarios A.1–A.9
# Requires Functions_TSIA_2.R.
#
# The original simulations were run separately for each scenario
# on an HPC cluster using 40 cores for parallel estimation.
# For convenience, the scenario-specific scripts have been
# consolidated into a single script.


source("Functions_TSIA_2.R")
output_dir <- "results"   # change as needed
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

x_range <- 10
seed <- 12345
num_sim <- 1000
para_true_ref <- c(10, 30, 15, 6, 1)  # min, max, slope, ED50, sigma
para_initiate <- c(5, 25, 2, log(1), 2)

scenarios <- data.frame(
  scenario = c("A1","A2", "A3", "A4", "A5", "A6", "A7", "A8", "A9"),
  suffix = c("2_100","2_200", "2_500", "3_15", "3_20", "4_10", "4_20", "5_2", "5_3"),
  sample_size = c(100, 200, 500, 200, 200, 200, 200, 200, 200),
  nstudies = c(10, 10, 10, 15, 20, 10, 10, 10, 10),
  ncp = c(1, 1,1, 1, 1, 1, 1, 2, 3),
  slope = c(15,15,15, 15, 15, 10, 20, 15, 15)
)

for (j in seq_len(nrow(scenarios))) {
  cfg <- scenarios[j, ]

  sample_size <- cfg$sample_size
  nstudies <- cfg$nstudies
  ncp <- cfg$ncp
  para_true <- para_true_ref
  para_true[3] <- cfg$slope

  set.seed(seed)  # set seed for each scenario
  outcomes_new <- pbmclapply(matrix(seq_len(num_sim)), function(k) {
    DGP_complete(cp = ncp, parameters = para_true, func = four_para_logistic)
  }, mc.cores = 1)

  result_whole <- parallel::mclapply(matrix(seq_len(num_sim)), function(i) {
    try(
    alternating_theta_sigma_estimation(
      para_ini = para_initiate, dataa = outcomes_new[[i]]
    ),
    silent = TRUE
    )
  }, mc.cores = 40)  

  dat_name <- paste0("dat_", cfg$suffix)
  res_name <- paste0("res_", cfg$suffix)
  assign(dat_name, outcomes_new)
  assign(res_name, result_whole)
  save(list = c(dat_name, res_name),
       file = file.path(output_dir, paste0("res_", cfg$suffix, ".RData")))
  rm(list = c(dat_name, res_name))
  message("Completed ", cfg$scenario)
}

