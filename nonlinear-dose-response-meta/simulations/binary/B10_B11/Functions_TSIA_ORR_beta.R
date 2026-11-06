### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### Functions
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 


library(poisbinom)
library(ggplot2)
library(dplyr)
library(tidyr)
library(pbmcapply)
library(matrixStats)
library(reshape2)
library(stringr)


four_para_logistic <- function(x, theta){
  theta[1] + (theta[2]-theta[1])/(1+exp(theta[3]*(log(x)-log(theta[4]))))
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### data generation process
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 


AD_1study <- function(n, theta, a1,b1,x_range,upl, ncp, cp, func,min_n = 2){
  
  n_t <- n
  attempt <- 0
  
  repeat {
    attempt <- attempt + 1
    
    ## Generate cutpoints if not prespecified
    if (any(is.na(cp))) {
      cp_temp <- sort(sample(
        seq(x_range * 0.20, x_range * upl, x_range * 0.05),
        ncp
      ))
    } else {
      cp_temp <- cp
    }
    
    ## Generate biomarker values
    x <- x_range * rbeta(
      n = n_t,
      shape1 = a1,
      shape2 = b1
    )
    
    intervals <- c(0, cp_temp, x_range)
    
    cut_interval <- cut(
      x,
      breaks = intervals,
      include.lowest = TRUE
    )
    
    interval_n <- table(cut_interval)
    
    ## Require at least min_n observations in every interval
    if (all(interval_n >= min_n)) {
      break
    }
  } 

  
  log_odds <- four_para_logistic(x, theta)
  p_t = exp(log_odds)/(1+exp(log_odds))
  y_t <- rbinom(n_t, 1, prob = p_t)

  dat <- data.frame(x = x, p = p_t, y = y_t)
  
  
  dat$cut_interval <- cut_interval
  
  dat_agg <- dat %>% 
    group_by(cut_interval) %>% 
    summarise(count = sum(y), total = n(), prob = count/total)
  
  interval_mat <- matrix(as.numeric(unlist(strsplit(str_sub(dat_agg$cut_interval, 2, -2),","))),ncol = 2, byrow = T)
  dat_agg$start <- interval_mat[,1]
  dat_agg$end <- interval_mat[,2]
  dat_agg <- dat_agg %>% mutate(assigned_val = (start + end)/2)
  ## Optional: record number of generation attempts
  dat_agg$generation_attempts <- attempt
  
  return (dat_agg)
}

AD_all <- function(n, theta, a1,b1, x_range,upl, ncp, cp, func, nstudies){
  mylist <- list()
  
  for(i in 1: nstudies){
    
    mylist[[i]] <- AD_1study(n, theta, a1,b1, x_range,upl, ncp, cp, func)
    mylist[[i]]$study_id <- as.factor(i)
  }
  
  return(mylist)
}


AD_complete <- function(n, theta, a1,b1, x_range,upl, ncp, cp = NA, func, nstudies){
  
  Many_studies <- AD_all(n, theta, a1,b1, x_range,upl, ncp, cp, func, nstudies)
  
  outcome <- do.call(rbind, Many_studies)
  return(outcome)
}




### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

### Inference process

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

### estimate mean function

AD_mean_est <- function(para, func, dataa, m = 50){ 
  set.seed(12345)
  theta <- para
  theta[4] <- exp(theta[4])
  
  count = dataa$count
  total = dataa$total
  prob = dataa$prob
  start = dataa$start
  end = dataa$end
  
  log_P_y = rep(0, m)
  
  x_interval_sample = matrix(runif(total*m, start, end), nrow = m)
  
  log_odds = four_para_logistic(x_interval_sample, theta)
  
  #p_mu = exp(log_odds)/(1+exp(log_odds))
  p_mu = plogis(log_odds)
  log_P_y = apply(p_mu, 1, function(p) dpoisbinom(count, p, log_d = T))
  
  
  if (all(is.na(log_P_y) | is.infinite(log_P_y))){
    log_likelihood = -1e10 
  }else{
    log_likelihood = matrixStats::logSumExp(log_P_y,na.rm = T) - log(sum(!is.na(log_P_y)))
  }
  
  return(log_likelihood)
}


all_study_mean_est <- function(para, func, all_dataa, m = 500){
  #set.seed(12345)
  k = dim(all_dataa)[1]
  # print(k)
  logsumexp_w = rep(0, k)
  
  for (i in 1:k){
    # print(i)
    logsumexp_w[i] = AD_mean_est(para, func, all_dataa[i,], m)
    
    
  }
  
  temp = para
  temp[4] = exp(temp[4])
  # print(temp)

  # print(sum(logsumexp_w))
  return(sum(logsumexp_w))
}



AD_estimate <- function(para_ini, dataa, m = 1500){
  
  result_step1 = optim(para_ini, all_study_mean_est, 
                       func = four_para_logistic, 
                       all_dataa = dataa,
				   m = m,
                       method = "L-BFGS-B",
                       lower = c(-5,-5,0,-6.9),
                       upper = c(5,5,Inf,0),
                       control = list(factr = 1e7, fnscale=-1),
                       hessian = TRUE)
  
  min_estimate = result_step1$par[1]
  max_estimate = result_step1$par[2]
  slope_estimate = result_step1$par[3]
  ed50_estimate = exp(result_step1$par[4])
  print(result_step1$par)
  
  # fisher_info<-solve(-result_step1$hessian)
  # prop_sigma<-sqrt(diag(fisher_info))
  
  
  # print(c(min_estimate, max_estimate, slope_estimate, ed50_estimate))
  return (list(c(min_estimate, max_estimate, slope_estimate, ed50_estimate),
            result_step1$hessian,result_step1))
}

AD_estimate_error_free <- function(para_ini, dataa){
  try(AD_estimate(para_ini, dataa))
}


