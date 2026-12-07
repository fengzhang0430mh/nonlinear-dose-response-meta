# A single R script to process all simulation scenarios sequentially
#          and combine the results into a final summary table.

# --- 1. Load Required Libraries ---
cat("Loading required libraries...\n")
# Ensure dplyr is installed: install.packages("dplyr")
library(dplyr)
library(readr)

# --- 2. Define All Helper and Processing Functions ---

####### Functions for calculating exclusion criteria #######
get_convergence_vector <- function(data){
  sapply(data, function(x) {
    if (!is.null(x) && is.list(x) && length(x) >= 3 &&
        !is.null(x[[3]]$convergence)) {
      return(x[[3]]$convergence)
    } else {
      return(NA)
    }
  })
}


# Helper: get Var(min,max,slope,ed50) from Hessian on (a,delta,slope,z)
# res[[3]]$par must be c(a,delta,slope,z)
delta_var_from_reparam <- function(res, use_ginv_if_singular = TRUE) {
  H <- res[[2]]
  if (!is.matrix(H) || any(is.na(H))) return(NULL)
  
  info_mat <- -H  # observed info for maximization (fnscale=-1)
  V_theta <- tryCatch(solve(info_mat), error = function(e) NULL)
  if (is.null(V_theta)) {
    if (!use_ginv_if_singular) return(NULL)
    if (!requireNamespace("MASS", quietly = TRUE)) return(NULL)
    V_theta <- MASS::ginv(info_mat)
  }
  
  # Reparam values
  par_theta <- res[[3]]$par
  if (is.null(par_theta) || length(par_theta) < 4) return(NULL)
  
  a     <- par_theta[1]
  delta <- par_theta[2]
  slope <- par_theta[3]
  z     <- par_theta[4]
  
  # Build Jacobian J = d(min,max,slope,ed50)/d(a,delta,slope,z)
  # min = a
  # max = a + exp(delta)
  # slope = slope
  # ed50 = plogis(z)
  ed50 <- plogis(z)
  
  J <- matrix(0, nrow = 4, ncol = 4)
  J[1, 1] <- 1                      # d min / d a
  J[2, 1] <- 1                      # d max / d a
  J[2, 2] <- exp(delta)             # d max / d delta
  J[3, 3] <- 1                      # d slope / d slope
  J[4, 4] <- ed50 * (1 - ed50)      # d ed50 / d z
  
  V_est <- J %*% V_theta %*% t(J)
  return(list(V_theta = V_theta, V_est = V_est, theta = par_theta))
}

Check_ill_cond4 <- function(data, rcond_threshold){
  all_simulation_results <- data
  singular_indices <- c()
  ill_conditioned_indices <- c()
  
  for (i in seq_along(all_simulation_results)) {
    current_result <- all_simulation_results[[i]]
    if (is.null(current_result) || length(current_result) < 3 ||
        is.null(current_result[[2]])) {
      singular_indices <- c(singular_indices, i)
      next
    }
    
    H <- current_result[[2]]
    if (!is.matrix(H) || any(is.na(H))) {
      singular_indices <- c(singular_indices, i)
      next
    }
    
    info_mat <- -H
    inv_try <- try(solve(info_mat), silent = TRUE)
    if (inherits(inv_try, "try-error")) {
      singular_indices <- c(singular_indices, i)
    } else {
      if (rcond(info_mat) < rcond_threshold) {
        ill_conditioned_indices <- c(ill_conditioned_indices, i)
      }
    }
  }
  
  cat("--- Hessian/Info Matrix Check ---\n")
  cat("Number of singular info matrices (failed to invert):", length(singular_indices), "\n")
  cat("Number of ill-conditioned info matrices (rcond <", rcond_threshold, "):", length(ill_conditioned_indices), "\n")
  return(unique(c(singular_indices, ill_conditioned_indices)))
}


evaluate_performance2 <- function(result_list, true_values, alpha = 0.05,
                                  use_ginv_if_singular = TRUE) {
  param_names <- c("beta_min", "beta_max", "beta_slope", "beta_ED50")
  
  if (length(result_list) == 0) {
    warning("Result list is empty after applying exclusion criteria. Returning empty summary.")
    return(data.frame(
      Parameter = param_names, True = true_values, Bias = NA, Median_bias = NA,
      Trimmed_bias = NA, Emp_SE = NA, Model_SE = NA, MSE = NA, Coverage = NA,
      Mean_CI_Width = NA, n_retained= 0
    ))
  }
  
  res_test <- t(sapply(result_list, "[[", 1))
  res_test <- as.data.frame(res_test)
  colnames(res_test) <- param_names
  res_test$id <- seq_len(nrow(res_test))
  
  n_sim <- nrow(res_test)
  ID <- res_test$id
  
  estimates <- model_se <- coverage <- ci_width <-
    matrix(NA, nrow = n_sim, ncol = length(param_names))
  
  for (i in 1:n_sim) {
    res <- result_list[[ID[i]]]
    if (is.null(res) || length(res) < 3) next
    
    est <- c(res[[1]])
    estimates[i, ] <- est
    
    dv <- delta_var_from_reparam(res, use_ginv_if_singular = use_ginv_if_singular)
    if (is.null(dv)) next
    
    V_est <- dv$V_est
    se_vec <- sqrt(pmax(diag(V_est), 0))
    
    zcrit <- qnorm(1 - alpha/2)
    lower <- est - zcrit * se_vec
    upper <- est + zcrit * se_vec
    
    z_hat <- dv$theta[4]
    se_z  <- sqrt(pmax(dv$V_theta[4,4], 0))
    lower[4] <- plogis(z_hat - zcrit * se_z)
    upper[4] <- plogis(z_hat + zcrit * se_z)
    
    coverage[i, ] <- (lower <= true_values) & (upper >= true_values)
    ci_width[i, ] <- upper - lower
    model_se[i, ] <- se_vec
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
  para_true_ref <- c(min_true_ref = -1.3, max_true_ref = 1.3, slope_true_ref = slope, ed50_true_ref = .5)
  list_of_elements <- lapply(data, function(x) x)
  list_of_elements_clean <- if(isTRUE(criteria)) list_of_elements else list_of_elements[criteria]
  performance_summary <- evaluate_performance2(list_of_elements_clean, para_true_ref)
  print(performance_summary)
  return(performance_summary)
}




# --- 3. Main Processing Function to Run for a Single Scenario ---
process_scenario <- function(scen) {
  cat("\n=========================================================\n")
  cat(paste0("========== PROCESSING SCENARIO: ", scen, " ==========\n"))
  cat("=========================================================\n\n")
  
  # --- Construct Paths and Read Data ---
  base_dir <- getwd()
  results_dir <- file.path(base_dir)
  summary_dir <<- file.path(base_dir) # Use <<- to assign to global env
  
  if (!dir.exists(summary_dir)) {
    dir.create(summary_dir, recursive = TRUE)
  }
  
  file_path = file.path(results_dir, paste0("scenario", scen))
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
  
  # --- Set True Slope ---
  if (scen %in% c(1, 2, 3,4,5)) true_slope <- 10 else 
    if (scen %in% c(6)) true_slope <- 5 else 
      if (scen %in% c(7)) true_slope <- 15 else {
        warning("Unknown slope for scenario ", scen, "- SKIPPING"); return(NULL)
      }
  
  # --- Calculate Exclusion Criteria ---
  convergne_v <- get_convergence_vector(combined_data)
  non_converged_indices <- which(convergne_v != 0)
  s_H_M <- Check_ill_cond4(combined_data, 1e-7)

  excluded_indices <- unique(c(non_converged_indices, s_H_M))

  e_criteria <- if(length(excluded_indices) > 0) -excluded_indices else TRUE
  cat("Total simulations to exclude:", length(excluded_indices), "\n")
  final_summary <- OC_rs(data = combined_data, slope = true_slope, criteria = e_criteria)
  
  final_summary$n_non_converged<-length(non_converged_indices)
  final_summary$n_nogoodHessian<-length(s_H_M)

  
  output_filename <- file.path(summary_dir, paste0("summary_scenario_", scen, ".csv"))
  write.csv(final_summary, file = output_filename, row.names = FALSE)
  cat("\n--- Results for Scenario", scen, "saved to", output_filename, "---\n")
  
  return(final_summary)
}

# --- 4. Loop Through and Execute All Scenarios ---
scenarios_to_run <- 1:7
lapply(scenarios_to_run, process_scenario)

# --- 5. Combine All Individual Summaries into a Master File ---
cat("\n=========================================================\n")
cat("======= COMBINING ALL SCENARIO SUMMARIES =======\n")
cat("=========================================================\n\n")

summary_dir <- getwd()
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