results_dir<-"B2 results" 
scen=" "

rm(combined_data)

file_path = file.path(results_dir, paste0("CT80_CE95_scenario_", scen))
RData_files = list.files(file_path, pattern = ".RData", full.names = TRUE)

if (length(RData_files) == 0) {
  warning(paste("No RData files found for scenario", scen, "- SKIPPING"), call. = FALSE)
  return(NULL)
}

all_data_lists <- list()
for (file in RData_files) {
  temp_env <- new.env()
  load(file, envir = temp_env)
  if ("result_whole" %in% names(temp_env)) {
    all_data_lists[[file]] <- temp_env$result_whole
  }
}

if (length(all_data_lists) == 0) {
  warning(paste("No 'result_whole' objects loaded for scenario", scen, "- SKIPPING"), call. = FALSE)
  return(NULL)
}

combined_data <- do.call(c, all_data_lists)
cat("Total simulations loaded:", length(combined_data), "\n")

true_slope <- 10

combined_data <- lapply(combined_data, `[[`, 1)

# --- Calculate Exclusion Criteria ---
convergne_v <- get_convergence_vector(combined_data)
non_converged_indices <- which(convergne_v != 0)
s_H_M <- Check_ill_cond4(combined_data, 1e-7)
excluded_indices <- unique(c(non_converged_indices, s_H_M))
e_criteria <- if(length(excluded_indices) > 0) -excluded_indices else TRUE
cat("Total simulations to exclude:", length(excluded_indices), "\n")

# --- Run Analysis and Save Results ---
e_criteria2<-unique(c(e_criteria))
res_1<-combined_data[e_criteria2]


### true values
min_true_ref = -1.3
max_true_ref = 1.3
slope_true_ref = true_slope
ed50_true_ref = 0.5
a_true_ref = 1
para_true_ref = c(min_true_ref, max_true_ref, slope_true_ref, ed50_true_ref)


true_vals <- para_true_ref
true_vals2 <- c(min_true_ref, max_true_ref, slope_true_ref, ed50_true_ref,a_true_ref )


# --- Run Analysis and Save Results ---
null_indices <- which(sapply(res_1, is.null))

##########
performance_new <- lapply(
  if(length(null_indices)!=0){res_1[-null_indices]} else {res_1},
  function(res) {
    
    theta_hat <- res[[1]]
    
    c(
      IAE = calc_IAE(theta_hat, true_vals2,
                     xrange = 1,
                     true_func = five_para_logistic,
                     fitted_func = four_para_logistic),
      ED50_error = theta_hat[4] - 0.5
    )
  }
)


performance_new2  <- do.call(rbind, performance_new)

rownames(performance_new2)  <- NULL

# ---------------------------------------------------
# Step 4: Summarize performance
# ---------------------------------------------------

summary_B2 <- data.frame(
  #Scenario = "B.2",
  MIAE = mean(performance_new2[, "IAE"]),
  ED50_Bias = mean(performance_new2[, "ED50_error"]),
  ED50_rMSE = sqrt(
    mean(performance_new2[, "ED50_error"]^2)
  )
)

print(summary_B2)

summary_B2$n_non_converged<-length(non_converged_indices)
summary_B2$n_nogoodHessian<-length(s_H_M)
summary_B2$n_e_criteria<-length(e_criteria2)

final_summary <- summary_B2


