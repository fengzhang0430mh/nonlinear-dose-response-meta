# GLTE estimation and performance evaluation: A.2
# Requires Functions_TSIA_2.R.
# The same procedure applies to A.1–A.9.
# Update the input dataset and true parameter values as needed.

library(parallel)
source("Functions_TSIA_2.R")

# Scenario settings for A.1–A.9
# scenario: A.1, A.2, A.3, A.4, A.5, A.6, A.7, A.8, A.9
# suffix:   2_100, 2_200, 2_500, 3_15, 3_20, 4_10, 4_20, 5_2, 5_3
# slope:    15, 15, 15, 15, 15, 10, 20, 15, 15


### true values
min_true_ref = 10
max_true_ref = 30
slope_true_ref = 15
ed50_true_ref = 6
sig_true_ref = 1
para_true_ref = c(min_true_ref, max_true_ref, slope_true_ref, ed50_true_ref, sig_true_ref)

para_true = para_true_ref
n_sim <- 1000

results_dir <- "results"  # change to "." if .RData files are here
file <- file.path(results_dir, paste0("res_", "2_200", ".Rdata"))
load(file)

result_whole <- list()


result_whole = mclapply(matrix(seq(1,n_sim)), function(i){standard_approch(dataa = dat_2_200[[i]], true_val=para_true [-5] 
)}, mc.cores = 1) # update data if needed 


results<-result_whole
n_sim <- length(results)
true_val<-para_true_ref[-5]
# Extract estimates and SEs
estimates <- t(sapply(results, `[[`, 1))  # rows: simulations, cols: parameters
bias_mat <- t(sapply(results, `[[`, 2))
se_mat   <- t(sapply(results, `[[`, 3))

## checking se =NA
na_rows <- apply(se_mat, 1, function(x) anyNA(x))  # returns a logical vector
excluded<-which(na_rows==T)
excluded2 <- if(length(excluded) > 0) -excluded  else TRUE

results<-result_whole[c(excluded2)]


n_sim <- length(results)
n_sim
true_val<-para_true_ref[-5]
# Extract estimates and SEs
estimates <- t(sapply(results, `[[`, 1))  # rows: simulations, cols: parameters
bias_mat <- t(sapply(results, `[[`, 2))
se_mat   <- t(sapply(results, `[[`, 3))


# Compute statistics
mean_est <- colMeans(estimates)
bias     <- colMeans(bias_mat)
emp_se   <- apply(estimates, 2, sd)
mean_se  <- colMeans(se_mat)
mse      <- colMeans((estimates - matrix(true_val, n_sim, length(true_val), byrow=TRUE))^2)

# Compute 95% CI coverage
lower_ci <- estimates - 1.96 * se_mat
upper_ci <- estimates + 1.96 * se_mat
covered  <- (lower_ci <= matrix(true_val, n_sim, 4, byrow = TRUE)) &
  (upper_ci >= matrix(true_val, n_sim, 4, byrow = TRUE))
coverage_rate <- colMeans(covered)

# Mean CI width
ci_width <- upper_ci - lower_ci
mean_width <- colMeans(ci_width)

## save  CI width
# GLTE_CIwidth<-as.data.frame(ci_width)
# colnames(GLTE_CIwidth)<-c("beta_min", "beta_max", "beta_slope", "beta_ED50")


# Combine into a data.frame
OC_results <- data.frame(
  Parameter = c("beta_min", "beta_max", "beta_slope", "beta_ED50"),
  Bias      = bias,
  Emp_SE    = emp_se,
  Model_SE   = mean_se,
  MSE       = mse,
  Coverage  = coverage_rate,
  Mean_CI_Width = mean_width
)

print(OC_results)




