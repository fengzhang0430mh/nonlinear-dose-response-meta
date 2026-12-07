# A single R script to process all simulation scenarios sequentially
#          and combine the results into a final summary table.


# --- 1. Load Required Libraries ---
cat("Loading required libraries...\n")
# Ensure dplyr is installed: install.packages("dplyr")
library(dplyr)
library(readr)

# --- 2. Define All Helper and Processing Functions ---
# These are copied directly from your 'summary_processor.R' script.

####### Functions for calculating exclusion criteria #######
get_convergence_vector <- function(data){
  sapply(data, function(x) {
    if (!inherits(x, "try-error")
        # |
        # !is.null(x$converged)
    ) 
    {
      return(x$converged)
    } else {
      return(NA) # Return NA for malformed entries
    }
  })
}


Check_ill_cond4 <- function(data, rcond_threshold){
  all_simulation_results <- data
  singular_indices <- c()
  ill_conditioned_indices <- c()
  
  for (i in seq_along(all_simulation_results)) {
    current_result <- all_simulation_results[[i]]
    if (is.null(current_result) || length(current_result) < 1||inherits(current_result, "try-error")==T ) {
      singular_indices <- c(singular_indices, i)
      next
    }
    hessian_matrix <- current_result$theta_hessian
    if (!is.matrix(hessian_matrix) || any(is.na(hessian_matrix))) {
      singular_indices <- c(singular_indices, i)
      next
    }
    error_occurred <- inherits(try(solve(hessian_matrix), silent = TRUE), "try-error")
    if (error_occurred) {
      singular_indices <- c(singular_indices, i)
    } else {
      if (rcond(hessian_matrix) < rcond_threshold) {
        ill_conditioned_indices <- c(ill_conditioned_indices, i)
      }
    }
  }
  cat("--- Hessian Matrix Check ---\n")
  cat("Number of singular Hessians (failed to invert):", length(singular_indices), "\n")
  cat("Number of ill-conditioned Hessians (rcond <", rcond_threshold, "):", length(ill_conditioned_indices), "\n")
  return(unique(c(singular_indices, ill_conditioned_indices)))
}


evaluate_performance <- function(result_list, true_values, alpha = 0.05) {
  n_sim <- length(result_list)
  param_names <- c("beta_min", "beta_max", "beta_slope", "beta_ED50", "sigma")
  n_param <- length(param_names)
  
  # Storage
  estimates <- matrix(NA, nrow = n_sim, ncol = n_param)
  model_se <- matrix(NA, nrow = n_sim, ncol = n_param)
  coverage <- matrix(NA, nrow = n_sim, ncol = n_param)
  ci_width <- matrix(NA, nrow = n_sim, ncol = n_param)
  
  for (i in 1:n_sim) {
    res <- result_list[[i]]
    if (is.null(res)) next
    
    theta <- res$theta
    sigma <- res$sigma
    est <- c(theta, sigma)
    estimates[i, ] <- est
    
    # Model-based SEs from Hessians
    if (inherits(try(solve(res$theta_hessian), silent = TRUE), "try-error")) next
    if (inherits(try(solve(res$sigma_hessian), silent = TRUE), "try-error")) next
    
    cov_theta <- solve(-res$theta_hessian)
    cov_sigma <- solve(-res$sigma_hessian)
    
    se_theta <- sqrt(diag(cov_theta))
    
    # ED50 = exp(eta), SE(ED50) ≈ exp(eta) * SE(eta).
    # 95% CI: exp(eta ± 1.96*SE(eta))
    
    se_ed50 <- res$theta[4]* se_theta[4]  # delta method
    se_sigma <- res$sigma * sqrt(cov_sigma[1,1])  # delta method
    se_vec <- c(se_theta[1:4], se_sigma)
    
    
    # Confidence intervals
    lower <- est - qnorm(1 - alpha/2) * se_vec
    upper <- est + qnorm(1 - alpha/2) * se_vec
    
    lower[4] <- exp(log(est[4]) - qnorm(1 - alpha/2) * se_vec[4])
    upper[4] <- exp(log(est[4]) + qnorm(1 - alpha/2) * se_vec[4])
    
    coverage[i, ] <- (lower <= true_values) & (upper >= true_values)
    ci_width[i, ] <- upper - lower
    se_vec <- c(se_theta[1:3], se_ed50, se_sigma)
    model_se[i, ] <- se_vec
    
  }
  
  # Summarize
  #estimates[,4]<-exp(estimates[,4])
  mean_est <- colMeans(estimates, na.rm = TRUE)
  bias <- mean_est - true_values
  emp_se <- apply(estimates, 2, sd, na.rm = TRUE)
  mean_model_se <- colMeans(model_se, na.rm = TRUE)
  mse <- bias^2 + emp_se^2
  coverage_rate <- colMeans(coverage, na.rm = TRUE)
  mean_ci_width <- colMeans(ci_width, na.rm = TRUE)
  
  # Output
  result_df <- data.frame(
    Parameter = param_names,
    True = true_values,
    Bias = round(bias, 4),
    Emp_SE = round(emp_se, 4),
    Model_SE = round(mean_model_se, 4),
    MSE = round(mse, 4),
    Coverage = round(coverage_rate, 4),
    Mean_CI_Width = round(mean_ci_width, 4)
  )
  
  return(result_df)
}



# --- 3. Main Processing Function to Run for a Single Scenario ---
process_scenario <- function(scen) {
  cat("\n=========================================================\n")
  cat(paste0("========== PROCESSING SCENARIO: ", scen, " ==========\n"))
  cat("=========================================================\n\n")

  # --- Construct Paths and Read Data ---
  base_dir <- file.path(Sys.getenv("PROJECT_ROOT", unset = "."), "simulation_output")
  results_dir <- file.path(base_dir, "results_csv_intermediate")
  summary_dir <<- file.path(base_dir, "results_summary") # Use <<- to assign to global env

  if (!dir.exists(summary_dir)) {
    dir.create(summary_dir, recursive = TRUE)
  }

  file_path = file.path(results_dir, paste0("CT80_CE95_scenario_", scen))
  RData_files = list.files(file_path, pattern = ".RData", full.names = TRUE)
  
  if (length(RData_files) == 0) {
    warning(paste("No RData files found for scenario", scen, "- SKIPPING"), call. = FALSE)
    return(NULL)
  }

  all_data_lists <- list()
  all_data_lists2 <- data_frame()
  all_data_lists3 <- c()
  for (file in RData_files) {
    temp_env <- new.env()
    load(file, envir = temp_env)
    if ("result_whole" %in% names(temp_env)) {
      all_data_lists[[file]] <- temp_env$result_whole
    }
    if ("computation_times" %in% names(temp_env)) {
      all_data_lists2<- rbind(all_data_lists2, data_frame(sim=names(temp_env$computation_times),time=temp_env$computation_times)) 
    }
    
    if ("failed_trials" %in% names(temp_env)) {
      all_data_lists3<- c(all_data_lists3, temp_env$failed_trials) 
    }
    
  }

  if (length(all_data_lists) == 0) {
    warning(paste("No 'result_whole' objects loaded for scenario", scen, "- SKIPPING"), call. = FALSE)
    return(NULL)
  }

  combined_data <- do.call(c, all_data_lists)
  combined_data2 <-all_data_lists2
  combined_data3 <-all_data_lists3
  cat("Total simulations loaded:", length(combined_data[-c(all_data_lists3)]), "\n")
  if (length(all_data_lists3)!=0) combined_data <-combined_data[-c(all_data_lists3)]
  # --- Set True Slope ---
  if (scen %in% c(1, 2, 3)) true_slope <- 15 else {
    warning("Unknown slope for scenario ", scen, "- SKIPPING"); return(NULL)
  }
  

  # --- Calculate Exclusion Criteria ---
  convergne_v <- get_convergence_vector(combined_data)
  non_converged_indices <- which(convergne_v != T | is.na(convergne_v))
  s_H_M <- Check_ill_cond4(combined_data, 1e-7)
  excluded_indices <- unique(c(non_converged_indices, s_H_M))
  e_criteria <- if(length(excluded_indices) > 0) -excluded_indices else TRUE
  cat("Total simulations to exclude:", length(excluded_indices), "\n")
  
  e_criteria2<-unique(c(e_criteria))
  res_1<-combined_data[e_criteria2]
  
  
  ### true values
  min_true_ref = 10
  max_true_ref = 30
  slope_true_ref = true_slope
  ed50_true_ref = 6
  sig_true_ref = 1
  para_true_ref = c(min_true_ref, max_true_ref, slope_true_ref, ed50_true_ref, sig_true_ref)
  
  
  true_vals <- para_true_ref

  
  # --- Run Analysis and Save Results ---
  performance_summary <- evaluate_performance(res_1, true_vals)
  performance_summary$n_non_converged<-length(non_converged_indices)
  performance_summary$n_nogoodHessian<-length(s_H_M)
  performance_summary$n_e_criteria<-length(e_criteria2)
  final_summary <- performance_summary
  
  ## add time 
  cat("N:",nrow(combined_data2), "\n")
  cat("Mean (seconds):", mean(combined_data2$time, na.rm = TRUE), "\n")
  cat("SD (seconds):", sd(combined_data2$time, na.rm = TRUE), "\n")
  cat("Median (seconds):", median(combined_data2$time, na.rm = TRUE), "\n")
  cat("Mean (minutes):", mean(combined_data2$time, na.rm = TRUE) / 60, "\n")
  final_summary$time_n<-nrow(combined_data2)
  final_summary$time_mean_sec<-mean(combined_data2$time, na.rm = TRUE)
  final_summary$time_sd_sec<-sd(combined_data2$time, na.rm = TRUE)
  final_summary$time_mean_min<-mean(combined_data2$time, na.rm = TRUE) / 60
  
  
  output_filename <- file.path(summary_dir, paste0("summary_scenario_", scen, ".csv"))
  write.csv(final_summary, file = output_filename, row.names = FALSE)
  output_filename2 <- file.path(summary_dir, paste0("summary_scenario_time_", scen, ".csv"))
  write.csv(combined_data2, file = output_filename2, row.names = FALSE)
  
  cat("\n--- Results for Scenario", scen, "saved to", output_filename, "---\n")
  
  return(final_summary)
}

# --- 4. Loop Through and Execute All Scenarios ---
scenarios_to_run <- 1:3
# Use lapply to run the processing function for each scenario.
# This will return a list of the summary data frames.
lapply(scenarios_to_run, process_scenario)

# --- 5. Combine All Individual Summaries into a Master File ---
cat("\n=========================================================\n")
cat("======= COMBINING ALL SCENARIO SUMMARIES =======\n")
cat("=========================================================\n\n")

summary_dir <- file.path(Sys.getenv("PROJECT_ROOT", unset = "."), "simulation_output/results_summary")
csv_files <- list.files(summary_dir, pattern = "^summary_scenario_\\d+\\.csv$", full.names = TRUE)

if(length(csv_files) > 0) {
  # Use bind_rows with .id to create a 'scenario' column automatically
  # from the names of the list elements.
  master_summary <- bind_rows(
    lapply(csv_files, function(f) {
      scen_num <- as.integer(gsub(".*_(\\d+)\\.csv$", "\\1", f))
      df <- read_csv(f, col_types = cols())
      df$scenario <- scen_num
      return(df)
    })
  ) %>%
    dplyr::select(scenario, everything()) %>% # Put scenario column first
    dplyr::arrange(scenario, Parameter)       # Sort the final table

  # Save the master file
  master_filename <- file.path(summary_dir, "summary_ALL_scenarios.csv")
  write.csv(master_summary, master_filename, row.names = FALSE)

  cat("Successfully combined", length(csv_files), "summaries into:\n", master_filename, "\n")
  print(head(master_summary))
} else {
  cat("No individual summary CSV files were found to combine.\n")
}

cat("\n--- All processing complete. ---\n")