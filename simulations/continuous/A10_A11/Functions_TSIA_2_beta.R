### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

### Functions

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 


library(dplyr)
library(pbmcapply)
library(matrixStats)
library(reshape2)
library(drc)



four_para_logistic <- function(x, theta){
  theta[1] + (theta[2]-theta[1])/(1+exp(theta[3]*(log(x)-log(theta[4]))))
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

### data generation process

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 


DGP_one <- function(sample_size, cp, parameters, a1,b1,x_range,upl, func,min_n=2){
  
  ### random location of cutpoints
  ncp <- cp
  cp <- sort(sample(seq(x_range*0.20,x_range*upl,x_range*0.10), ncp),decreasing = F)
  # cp <- array(c(cp))
  # cp <- sample(seq(40,80,20), 2)
  
  theta <- parameters[1:(length(parameters)-1)]
  sig <- tail(parameters, n=1)
  
  attempt <- 0
  ## x follows beta distribution here.
  repeat {
    attempt <- attempt + 1
    cp <- sort(sample(
      seq(x_range * 0.20, x_range * upl, x_range * 0.10),
      ncp
    ))
    
    x <- x_range * rbeta(
      n = sample_size,
      shape1 = a1,
      shape2 = b1
    )
    
    intervals <- c(0, cp, x_range)
    
    cut_interval <- cut(
      x,
      breaks = intervals,
      include.lowest = TRUE
    )
    
    interval_n <- table(cut_interval)
    
    if (all(interval_n >= min_n)) {
      break
    }
  }

  y <- func(x, theta) + rnorm(sample_size, 0, sig)
  # y <- b_min + (b_max-b_min)/(1+exp(b_slope*(log(x)-log(b_ed50))))
  dat <- data.frame(x,y)
  
  k <- length(intervals)
  dat$cut_interval <- cut_interval
  
  ### available aggregated data (AD)
  y_ad <- dat %>% group_by(cut_interval) %>% summarise(mean = mean(y), sd = sd(y), n = n()) 
  
  y_ad$start <- NA
  y_ad$end <- NA
  
  for(i in 1:(k-1)){
    temp <- c(intervals[i],intervals[i+1])
    y_ad$start[i] <- temp[1]
    y_ad$end[i] <- temp[2]
  }
  y_ad$exp_point <- 0.5*(y_ad$start + y_ad$end)
  # Save number of generation attempts
  y_ad$generation_attempts <- attempt
  
  return(as.data.frame(y_ad))
}


DGP_all <- function(sample_size, cp, parameters, a1,b1,x_range,upl, func){
  mylist <- list()
  
  for(i in 1: nstudies){
    
    mylist[[i]] <- DGP_one(sample_size, cp, parameters, a1,b1,x_range,upl, func)
    mylist[[i]]$study_id <- i
  }
  
  return(mylist)
}


DGP_complete <- function(sample_size, cp, parameters, a1,b1,x_range,upl, func){
  
  Many_studies <- DGP_all(sample_size, cp, parameters, a1,b1,x_range,upl, func)
  
  outcome <- do.call(rbind, Many_studies)
  return(outcome)
}







### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

### Inference process

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

### estimate mean function

one_interval_mean_est <- function(para, func, dataa, m = 500){ 
  
  set.seed(12345)
  
  
  theta <- para[1:(length(para)-1)]
  theta[4] <- exp(theta[4])
  sig <- exp(tail(para,n = 1))
  
  
  n = dataa$n
  y_sd = dataa$sd
  y_mean = dataa$mean
  start = dataa$start
  end = dataa$end
  
  #log_w = rep(0, m)
  
  x_interval_sample = matrix(runif(n*m, start, end), nrow = m)
  y_mu = func(x_interval_sample, theta)
  
  #y_mu_mean = apply(y_mu, MARGIN = 1, mean)
  mu_bar <- apply(y_mu, 1, mean)          # E[f(X)] per replicate
  var_f  <- apply(y_mu, 1, var)           # Var[f(X)] per replicate
  sd_mean <- sqrt( (var_f + sig^2) / n )  # <-- key fix
  log_P_y <- dnorm(y_mean, mean = mu_bar, sd = sd_mean, log = TRUE)
  
  
  #log_P_y = dnorm(y_mean, mean = y_mu_mean, sd = sig/sqrt(n), log = T)
  
  
  # log_w = log_P_y #+ log_P_s2
  # print(log_P_s2)
  log_likelihood = logSumExp(log_P_y) - log(m)
  
  return(log_likelihood)
}

all_interval_mean_est <- function(para, func, all_dataa, m = 500){
  
  k = dim(all_dataa)[1]
  logsumexp_w = rep(0, k)
  
  for (i in 1:k){
    
    logsumexp_w[i] = one_interval_mean_est(para, func, all_dataa[i,], m)
    
    
  }
  # print(paste0(para[1], " ", exp(para[2])))
  # print(para)
  
  # print(sum(logsumexp_w))
  return(sum(logsumexp_w))
}

### estimate SD 

one_interval_sd <- function(para, func, estimates, dataa, m = 500){ 
  
  set.seed(12345)
  
  
  bb_min = estimates[1]
  bb_max = estimates[2]
  bb_slope = estimates[3]
  bb_ed50 = estimates[4]
  theta = c(bb_min, bb_max, bb_slope, bb_ed50)
  
  bbsig = exp(para[1])
  
  n = dataa$n
  y_sd = dataa$sd
  y_mean = dataa$mean
  start = dataa$start
  end = dataa$end
  
  
  x_interval_sample = matrix(runif(n*m, start, end), nrow = m)
  y_interval_sample = func(x_interval_sample, theta)
  y_interval_var = apply(y_interval_sample, MARGIN = 1, var)
  y_interval_sd_mean = sqrt(mean(y_interval_var + bbsig^2))
  mse = (y_sd - y_interval_sd_mean)^2
  return (mse)
}

all_interval_sd <- function(para, func, estimates, all_dataa, m = 500){
  
  k = dim(all_dataa)[1]
  mse_row = rep(0, k)
  
  for (i in 1:k){
    
    mse_row[i] = one_interval_sd(para, func, estimates, all_dataa[i,], m)
    
    
  }
  # print(para)
  
  # print(-sum(mse_row))
  return(-sum(mse_row))
}


  
## use standard approach to analyze data ##
## input: generated data ##
## return: mean, se, bias of each parameter ##

standard_approch <- function(dataa, true_val){
    
    df = as.data.frame(dataa)
    ryegrass.LL.4 <- drm(mean ~ exp_point, data = df, fct = LL.4(), weights = 1/(sd^2))
    out <- ryegrass.LL.4$coefficients
    slope <- out[[1]]
    min <- out[[2]]
    max <- out[[3]]
    ed50 <- out[[4]]
    
    slope_se <- summary(ryegrass.LL.4)$coefficients[1,2]
    min_se <- summary(ryegrass.LL.4)$coefficients[2,2]
    max_se <- summary(ryegrass.LL.4)$coefficients[3,2]
    ed50_se <- summary(ryegrass.LL.4)$coefficients[4,2]
    # return(slope)
    est_mean = c(min, max, slope, ed50)
    bias = est_mean - true_val
    se_mean = c(min_se, max_se, slope_se, ed50_se)
    return(list(est_mean, bias, se_mean))
  
}


one_interval_mean_est_iterative <- function(para, func, sig, dataa, m = 500){ 
  
  set.seed(12345)
  
  
  theta <- para
  theta[4] <- exp(theta[4])
  
  n = dataa$n
  y_sd = dataa$sd
  y_mean = dataa$mean
  start = dataa$start
  end = dataa$end
  

  
  x_interval_sample = matrix(runif(n*m, start, end), nrow = m)
  y_mu = func(x_interval_sample, theta)
  

  
  mu_bar <- apply(y_mu, 1, mean)          # E[f(X)] per replicate
  var_f  <- apply(y_mu, 1, var)           # Var[f(X)] per replicate
  sd_mean <- sqrt( (var_f + sig^2) / n )  
  log_P_y <- dnorm(y_mean, mean = mu_bar, sd = sd_mean, log = TRUE)
  
  

  log_likelihood = logSumExp(log_P_y) - log(m)
  
  return(log_likelihood)
}


all_interval_mean_est_iterative <- function(para, func, sig, all_dataa, m = 500){
  
  k = dim(all_dataa)[1]
  logsumexp_w = rep(0, k)
  
  for (i in 1:k){
    
    logsumexp_w[i] = one_interval_mean_est_iterative(para, func, sig, all_dataa[i,], m)
    
    
  }
  # print(paste0(para[1], " ", exp(para[2])))
  print(para)
  
  # print(sum(logsumexp_w))
  return(sum(logsumexp_w))
}



alternating_theta_sigma_estimation <- function(para_ini, dataa, 
                                               tol = 1e-3, max_iter = 10, m = 500) {
  theta_old <- para_ini[-5]
  sigma_old <- para_ini[5]
  converged <- FALSE
  
  for (i in 1:max_iter) {
    cat("----- Iteration:", i, "-----\n")
    
    # Step 1: Update theta
    if(i==1){
      cat("Initial Joint Estimation\n")
      res_joint <- optim(para_ini, 
                         all_interval_mean_est, 
                         func = four_para_logistic, 
                         all_dataa = dataa,
                         method = "L-BFGS-B", 
                         control = list(factr = 1e7, fnscale = -1), 
                         hessian = TRUE)
      
      sigma_old <- exp(res_joint$par[5])
      
      theta_new <- res_joint$par[1:4]
      ed50_transformed <- exp(theta_new[4])
      
      cat("Initial sigma: ", sigma_old, "\n")
      
    }else{

    slope_capped <- ifelse(theta_old[3] > 100, 10, theta_old[3])
    res_theta <- optim(c(theta_old[1:2],slope_capped,theta_old[4]), 
                       all_interval_mean_est_iterative, 
                       func = four_para_logistic, 
                       sig = sigma_old, 
                       all_dataa = dataa,
                       method = "L-BFGS-B", 
                       control = list(factr = 1e7, fnscale = -1), 
                       hessian = TRUE)
    theta_new <- res_theta$par
    ed50_transformed <- exp(theta_new[4])
    }

    cat("Updated theta: ", c(theta_new[1:3], ed50_transformed), "\n")
    
    # Step 2: Update sigma
    res_sigma <- optim(sigma_old, 
                       all_interval_sd, 
                       func = four_para_logistic, 
                       estimates = c(theta_new[1:3], ed50_transformed), 
                       all_dataa = dataa, 
                       method = "L-BFGS-B", 
                       control = list(factr = 1e7, fnscale = -1), 
                       hessian = TRUE)
    
    sigma_new <- exp(res_sigma$par)
    cat("Updated sigma: ", sigma_new, "\n")
    
    # Check changes
    theta_change <- max(abs(theta_new - theta_old))
    sigma_change <- abs(sigma_new - sigma_old)
    cat("Max theta change: ", theta_change, "\n")
    cat("Sigma change: ", sigma_change, "\n")
    
    if (theta_change < tol && sigma_change < tol) {
      cat("? Converged at iteration", i, "with tolerance <", tol, "\n")
      converged <- TRUE
      break
    }
    
    theta_old <- theta_new
    sigma_old <- sigma_new
  }
  
  if (!converged) {
    cat("?? Reached max_iter =", max_iter, "without convergence (tol =", tol, ")\n")
  }
  
  return(list(
    theta = c(theta_old[1:3], exp(theta_old[4])),
    sigma = sigma_old,
    theta_hessian = res_theta$hessian,
    sigma_hessian = res_sigma$hessian,
    converged = converged,
    iterations = i
  ))
}

