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


calc_IAE <- function(theta_hat, theta_true, xrange = 10,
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


# --- 3. Main Processing Function to Run for a Single Scenario ---
process_scenario <- function(scen) {
  cat("\n=========================================================\n")
  cat(paste0("========== PROCESSING SCENARIO: ", scen, " ==========\n"))
  cat("=========================================================\n\n")
  
  # --- Construct Paths and Read Data ---
  base_dir <- file.path(Sys.getenv("PROJECT_ROOT", unset = "."), "simulation_output")
  results_dir <- file.path(base_dir, "results_csv_intermediate")
  summary_dir <<- file.path(base_dir, "results_summary/forA12") # Use <<- to assign to global env
  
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
  if (length(combined_data3)!=0){
    cat("Total simulations loaded:", length(combined_data[-c(all_data_lists3)]), "\n")
    combined_data <-combined_data[-c(all_data_lists3)]}
  # --- Set True Slope ---
  if (scen %in% c(1,2,3)){true_slope <- 15
  true_a<-1}else {
    warning("Unknown slope for scenario ", scen, "- SKIPPING"); return(NULL)
  }
  
  # --- Set True ed50 ---
  if (scen %in% c(1, 2, 3)) true_ed50 <- 6 else {
        warning("Unknown slope for scenario ", scen, "- SKIPPING"); return(NULL)
      }
  

  # --- Calculate Exclusion Criteria ---
  convergne_v <- get_convergence_vector(combined_data)
  non_converged_indices <- which(unlist(convergne_v) != T | is.na(unlist(convergne_v)))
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
  ed50_true_ref = true_ed50
  a_true_ref = true_a
  sig_true_ref = 1

  true_vals2 <- c(min_true_ref, max_true_ref, slope_true_ref, ed50_true_ref,a_true_ref , sig_true_ref)
  
  
  # --- Run Analysis and Save Results ---

  null_indices <- which(sapply(res_1, is.null))
  
  ##########

  # test 4pl
  performance_new <- lapply(
    if(length(null_indices)!=0){res_1[-null_indices]} else {res_1},
    function(res) {

      theta_hat <- res$theta

      c(
        IAE = calc_IAE(theta_hat, true_vals2),
        ED50_error = theta_hat[4] - 6
      )
    }
  )
  # test 4pl end
  
  
  performance_new2  <- do.call(rbind, performance_new)
  
  rownames(performance_new2)  <- NULL
  
  # ---------------------------------------------------
  # Step 4: Summarize performance
  # ---------------------------------------------------
  

  summary_A12 <- data.frame(
    #Scenario = "A.12",
    MIAE = mean(performance_new2[, "IAE"]),
    ED50_Bias = mean(performance_new2[, "ED50_error"]),
    ED50_rMSE = sqrt(
      mean(performance_new2[, "ED50_error"]^2)
    )
  )
  
  print(summary_A12)
  
  summary_A12$n_non_converged<-length(non_converged_indices)
  summary_A12$n_nogoodHessian<-length(s_H_M)
  summary_A12$n_e_criteria<-length(e_criteria2)
  
  final_summary <- summary_A12
  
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
  
  
  
  
  ########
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

summary_dir <- file.path(Sys.getenv("PROJECT_ROOT", unset = "."), "simulation_output/results_summary/forA12")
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
  
    # dplyr::arrange(scenario, Parameter)       # Sort the final table
  
  # Save the master file
  master_filename <- file.path(summary_dir, "summary_ALL_scenarios.csv")
  write.csv(master_summary, master_filename, row.names = FALSE)
  
  cat("Successfully combined", length(csv_files), "summaries into:\n", master_filename, "\n")
  print(head(master_summary))
} else {
  cat("No individual summary CSV files were found to combine.\n")
}

cat("\n--- All processing complete. ---\n")