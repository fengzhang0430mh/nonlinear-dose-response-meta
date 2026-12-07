

## Functions
library(poisbinom)
library(ggplot2)
library(dplyr)
library(tidyr)
library(pbmcapply)
library(matrixStats)
library(reshape2)
library(stringr)
library(drc)

### dose_response_curve 

four_para_logistic <- function(x, theta){
  theta[1] + (theta[2]-theta[1])/(1+exp(theta[3]*(log(x)-log(theta[4]))))
}
### data generation process


AD_1study <- function(n, theta, x_range, ncp, cp, func){
  
  n_t <- n
  
  
  x <- runif(n=n_t, min=0, max=x_range)
  
  log_odds <- four_para_logistic(x, theta)
  p_t = exp(log_odds)/(1+exp(log_odds))
  y_t <- rbinom(n_t, 1, prob = p_t)
  # print(y_t)
  dat <- data.frame(x = x, p = p_t, y = y_t)
  
  
  if (any(is.na(cp))){
    cp <- sort(sample(seq(x_range*0.20,x_range*0.80,x_range*0.05), ncp),decreasing = F)
  }
  
  intervals <- c(0, cp, x_range)
  
  dat$cut_interval <- cut(x, intervals)
  
  dat_agg <- dat %>% 
    group_by(cut_interval) %>% 
    summarise(count = sum(y), total = n(), prob = count/total)
  
  interval_mat <- matrix(as.numeric(unlist(strsplit(str_sub(dat_agg$cut_interval, 2, -2),","))),ncol = 2, byrow = T)
  dat_agg$start <- interval_mat[,1]
  dat_agg$end <- interval_mat[,2]
  dat_agg <- dat_agg %>% mutate(assigned_val = (start + end)/2)
  
  return (dat_agg)
}

AD_all <- function(n, theta, x_range, ncp, cp, func, nstudies){
  mylist <- list()
  
  for(i in 1: nstudies){
    
    mylist[[i]] <- AD_1study(n, theta, x_range, ncp, cp, func)
    mylist[[i]]$study_id <- as.factor(i)
  }
  
  return(mylist)
}


AD_complete <- function(n, theta, x_range, ncp, cp = NA, func, nstudies){
  
  Many_studies <- AD_all(n, theta, x_range, ncp, cp, func, nstudies)
  
  outcome <- do.call(rbind, Many_studies)
  return(outcome)
}




