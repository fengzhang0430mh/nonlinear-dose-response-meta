### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### Functions for calculating exclusion criteria 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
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


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
###  Evaluate_performance
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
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

