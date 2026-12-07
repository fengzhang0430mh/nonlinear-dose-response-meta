# A single R script to process all simulation scenarios sequentially
#          and combine the results into a final summary table.
#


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
    if (!is.null(x) 
        && is.list(x) && length(x) > 0 && 
        is.list(x) && length(x) >= 3 && 
        !is.null(x[[3]]$convergence)
        ) {
      return(x[[3]]$convergence)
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
    if (is.null(current_result) || length(current_result) < 1 || 
        is.null(current_result) || length(current_result) < 2) {
      singular_indices <- c(singular_indices, i)
      next
    }
    hessian_matrix <- current_result[[2]]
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

evaluate_performance2 <- function(result_list, true_values, alpha = 0.05) {
  param_names <- c("beta_min", "beta_max", "beta_slope", "beta_ED50")
  if (length(result_list) == 0) {
    warning("Result list is empty after applying exclusion criteria. Returning empty summary.")
    return(data.frame(
      Parameter = param_names, True = true_values, Bias = NA, Median_bias = NA,
      Trimmed_bias = NA, Emp_SE = NA, Model_SE = NA, MSE = NA, Coverage = NA,
      Mean_CI_Width = NA, n_retained= 0
    ))
  }
  res_test = t(sapply(result_list, "[[", 1))
  res_test = as.data.frame(res_test)
  colnames(res_test) = param_names
  res_test$id = seq_len(nrow(res_test))

  n_sim <- nrow(res_test)
  ID = res_test$id
  estimates <- model_se <- coverage <- ci_width <- matrix(NA, nrow = n_sim, ncol = length(param_names))
  for (i in 1:n_sim) {
    res <- result_list[[ID[i]]]
    if (is.null(res) || inherits(try(solve(-res[[2]]), silent = TRUE), "try-error")) next
    theta <- res[[1]]
    est <- c(theta)
    estimates[i, ] <- est
    cov_theta <- solve(-res[[2]])
    se_theta <- sqrt(diag(cov_theta))
    se_vec <- se_theta[1:4]
    lower <- est - qnorm(1 - alpha/2) * se_vec
    upper <- est + qnorm(1 - alpha/2) * se_vec
    lower[4] <- exp(log(est[4]) - qnorm(1 - alpha/2) * se_theta[4])
    upper[4] <- exp(log(est[4]) + qnorm(1 - alpha/2) * se_theta[4])
    coverage[i, ] <- (lower <= true_values) & (upper >= true_values)
    ci_width[i, ] <- upper - lower
    model_se[i, ] <- c(se_theta[1:3], theta[4] * se_theta[4])
  }
  mean_est <- colMeans(estimates, na.rm = TRUE)
  bias <- mean_est - true_values
  trimmed_mean <- apply(estimates, 2, function(x) mean(x, trim = 0.05, na.rm = TRUE))
  trimmed_bias <- trimmed_mean - true_values
  median_est <- apply(estimates, 2, median, na.rm = TRUE)
  median_bias <- median_est - true_values
  emp_se <- apply(estimates, 2, sd, na.rm = TRUE)
  mean_model_se <- colMeans(model_se, na.rm = TRUE)
  mse <- bias^2 + emp_se^2
  coverage_rate <- colMeans(coverage, na.rm = TRUE)
  mean_ci_width <- colMeans(ci_width, na.rm = TRUE)
  data.frame(
    Parameter = param_names, True = true_values, Bias = round(bias, 4),
    Median_bias = round(median_bias, 4), Trimmed_bias = round(trimmed_bias, 4),
    Emp_SE = round(emp_se, 4), Model_SE = round(mean_model_se, 4), MSE = round(mse, 4),
    Coverage = round(coverage_rate, 4), Mean_CI_Width = round(mean_ci_width, 4),
    n_retained = length(result_list)
  )
}

OC_rs <- function(data, slope, criteria){
  para_true_ref = c(min_true_ref = -1.3, max_true_ref = 1.3, slope_true_ref = slope, ed50_true_ref = .5)
  list_of_elements <- lapply(data, function(x) x)
  list_of_elements_clean <- if(isTRUE(criteria)) list_of_elements else list_of_elements[criteria]
  performance_summary <- evaluate_performance2(list_of_elements_clean, para_true_ref)
  print(performance_summary)
  return(performance_summary)
}


# --- Additional A.12 curve-level performance ---
get_e <- function(ED50, b, a) {
  ED50 / (2^(1/a) - 1)^(1/b)
}

four_para_logistic <- function(x, theta) {
  theta[1] + (theta[2] - theta[1]) /
    (1 + exp(theta[3] * (log(x) - log(theta[4]))))
}

five_para_logistic <- function(x, theta) {
  theta[1] + (theta[2] - theta[1]) /
    (1 + exp(theta[3] * (log(x) - log(theta[4]))))^theta[5]
}



# --- Calculate IAE for each replicate ---
calc_IAE <- function(theta_hat, theta_true, xrange = 1,
                     true_func = four_para_logistic,
                     fitted_func = four_para_logistic
) {
  
  x <- seq(1e-6, xrange, length.out = 2001)
  
  y_hat <- fitted_func(x, theta_hat)
  y_true <- true_func(x, theta_true)
  
  abs_error <- abs(y_hat - y_true)
  
  # Trapezoidal integration
  sum(
    diff(x) *
      (head(abs_error, -1) + tail(abs_error, -1)) / 2
  ) / (xrange - 1e-6)
}



# scen=1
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
  for (file in RData_files) {
    temp_env <- new.env()
    load(file, envir = temp_env)
    if ("result_whole" %in% names(temp_env)) {
      all_data_lists[[file]] <- temp_env$result_whole
    }
    if ("computation_times" %in% names(temp_env)) {
      all_data_lists2<- rbind(all_data_lists2, data_frame(sim=names(temp_env$computation_times),time=temp_env$computation_times)) 
    }
    
  }

  if (length(all_data_lists) == 0) {
    warning(paste("No 'result_whole' objects loaded for scenario", scen, "- SKIPPING"), call. = FALSE)
    return(NULL)
  }

  combined_data <- do.call(c, all_data_lists)
  combined_data2 <-all_data_lists2
  cat("Total simulations loaded:", length(combined_data), "\n")

  # --- Set True Slope and alpha ---

  if (scen %in% c(1)){true_slope <- 10
  true_a<-2}else if (scen %in% c(2)) {true_slope <- 10
  true_a<-4}else if (scen %in% c(3)) {true_slope <- 10
  true_a<-0.5}else {
    warning("Unknown slope for scenario ", scen, "- SKIPPING"); return(NULL)
  }
  
  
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
  a_true_ref = true_a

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
  
  summary_B12 <- data.frame(
    #Scenario = "B.12",
    MIAE = mean(performance_new2[, "IAE"]),
    ED50_Bias = mean(performance_new2[, "ED50_error"]),
    ED50_rMSE = sqrt(
      mean(performance_new2[, "ED50_error"]^2)
    )
  )
  
  print(summary_B12)
  
  summary_B12$n_non_converged<-length(non_converged_indices)
  summary_B12$n_nogoodHessian<-length(s_H_M)
  summary_B12$n_e_criteria<-length(e_criteria2)
  
  final_summary <- summary_B12
  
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
scenarios_to_run <- 1:2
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
    dplyr::arrange(scenario)       # Sort the final table

  # Save the master file
  master_filename <- file.path(summary_dir, "summary_ALL_scenarios.csv")
  write.csv(master_summary, master_filename, row.names = FALSE)

  cat("Successfully combined", length(csv_files), "summaries into:\n", master_filename, "\n")
  print(head(master_summary))
} else {
  cat("No individual summary CSV files were found to combine.\n")
}

cat("\n--- All processing complete. ---\n")