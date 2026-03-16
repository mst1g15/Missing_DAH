# Project: NOTACS missing DAH90 project 
# Script Purpose: this R script contains functions to induce missingness in the DAH90 outcome
# Author: Mia Tackney 
# Date: 2026-03-16
# GitHub: https://github.com/mst1g15/Missing_DAH


#main function------------------------------------------------------------------

generate_missing <- function(boot_dat, alpha_param, nsamp){
  #boot_dat: bootstrapped full dataset
  #alpha_param: missing data pattern (character)
  #nsamp: number of trial participants in dataset 
  
  
  #Beta distribution parameters for partial missingness
  alpha_beta <- 4
  beta_beta <- 2
  
  age <- boot_dat$covar[, "age251"]
  sex <- boot_dat$covar[, "sexFemale"]
  

  #select alpha appropriate alpha parameters and construct linear predictor
  
  if(alpha_param=="MAR_Age"){
    
    alpha0 <- -1   # fully missing intercept
    alpha1 <- -2.0  # stronger age effect: older less fully missing
    
    beta0  <- -1.0  
    beta1  <- -1.5 
    
    # Linear predictors
    eta_full_missing <- alpha0 + alpha1*age
    eta_partial <- beta0 + beta1*age
    
    
  }else if(alpha_param=="MAR_Age_mid"){
    
    alpha0 <- -5  
    alpha1 <- -2.0  
    
    beta0  <- -1.0  
    beta1  <- -1.5  
    
    # Linear predictors
    eta_full_missing <- alpha0 + alpha1*age
    eta_partial <- beta0 + beta1*age
    
   
  }else if(alpha_param=="MAR_Age_low"){
    
    alpha0 <- -3  
    alpha1 <- -2.0 
    
    beta0  <- -2.0 
    beta1  <- -1.5 
    
    # Linear predictors
    eta_full_missing <- alpha0 + alpha1*age
    eta_partial <- beta0 + beta1*age
    
    # Softmax probabilities
    exp_partial <- exp(eta_partial)
    exp_full_missing <- exp(eta_full_missing)
    denom <- 1 + exp_partial + exp_full_missing
    
    pi_obs  <- 1 / denom           # fully observed
    pi_partial <- exp_partial / denom
    pi_full_missing <- exp_full_missing / denom
    
    
  }else if(alpha_param=="MAR_Age_high"){
    
    alpha0 <- -0.05
    alpha1 <- -2.0 
    
    beta0  <-  -0.5  
    beta1  <- -1.5 
    
    # Linear predictors
    eta_full_missing <- alpha0 + alpha1*age
    eta_partial <- beta0 + beta1*age
    
   
  }else if(alpha_param=="MAR_Sex"){
    
    alpha0 <- -2.5 
    alpha1 <- 0.8 
    
    beta0  <- -2.5  
    beta1  <- 0.5  
    
    # Linear predictors
    eta_full_missing <- alpha0 + alpha1*sex
    eta_partial <- beta0 + beta1*sex
    
    # Softmax probabilities
    exp_partial <- exp(eta_partial)
    exp_full_missing <- exp(eta_full_missing)
    denom <- 1 + exp_partial + exp_full_missing
    
    pi_obs  <- 1 / denom           # fully observed
    pi_partial <- exp_partial / denom
    pi_full_missing <- exp_full_missing / denom
    
    
  }else if(alpha_param=="MAR_Age_Sex"){
    

    alpha0 <- -0.5    # fully missing intercept
    alpha1 <- -2.0   # age effect (older less fully missing)
    alpha2 <- 0.5    # sex effect (female more fully missing)
    
    beta0  <- -1.0   # partial missing intercept
    beta1  <- -1   # age effect (older less partial)
    beta2  <- 0.2    # sex effect (female slightly more partial)
    
    # Linear predictors
    eta_full_missing <- alpha0 + alpha1*age + alpha2*sex
    eta_partial <- beta0 + beta1*age + beta2*sex
    
  
  }else if(alpha_param=="MNAR_Age"){
    
    response <- boot_dat$dah
    
    alpha0 <- -0.1    # fully missing intercept
    alpha1 <- -1.5    # age effect: older less fully missing
    alpha2 <- -0.018    # outcome effect: lower Y more fully missing
    
    beta0  <- -0.1    # partial missing intercept
    beta1  <- -0.50    # age effect: older less partial
    beta2  <- -0.01   # outcome effect: lower Y more partial
    
    # Linear predictors
    eta_full_missing <- alpha0 + alpha1*age + alpha2*response
    eta_partial <- beta0 + beta1*age + beta2*response
    
    
    
  }
  
  
  if(alpha_param=="MCAR"){
    
    pi_obs <- rep(0.95, nsamp)       # no missingness
    pi_full_missing <- rep(0.03, nsamp)       # fully missing
    pi_partial <- rep(0.02, nsamp)  # partial missing
    
    
  }else{
    
    #for MAR and MNAR: use softmax transformation first 
    exp_partial <- exp(eta_partial)
    exp_full_missing <- exp(eta_full_missing)
    denom <- 1 + exp_partial + exp_full_missing
    
    pi_obs  <- 1 / denom           # fully observed
    pi_partial <- exp_partial / denom
    pi_full_missing <- exp_full_missing / denom
    
    
  } 
  
  #now get missing data status for each individual 
  u <- runif(nsamp)
  M <- numeric(nsamp)
  
  for(i in 1:nsamp){
    if(u[i] < pi_obs[i]){
      M[i] <- 0       # fully observed
    } else if(u[i] < pi_obs[i] + pi_partial[i]){
      M[i] <- rbeta(1, alpha_beta, beta_beta)  # partially missing
    } else {
      M[i] <- 1       # fully missing
    }
  }
  
  
  #hist(M)
  
  #create outcome - start with copy 
  boot_dat_new <- boot_dat
  
  #for purpose of MI-composite and MI-components: make entire y1 missing - not partial missingness
  boot_dat_new$y1[which(as.logical(M>0)), ] <- NA
  boot_dat_new$dah[which(as.logical(M>0)),] <- NA
  
  #number of days in y1: 90-length of y0 - also denominator denoted bd
  q1 <- 90-boot_dat$y0
  
  #number of days in y1 which is missing
  q1_miss <- round(M*q1)
  
  #number of days in y1 which is observed
  q1_obs <- q1-q1_miss
  
  true_y1 <- as.numeric(boot_dat$y1)
  
  #create partially missing y1
  if(alpha_param=="MNAR_Age"){
  
    #number of days in post-index period (with partial missingness) minus
    #number of missing days and number of days alive and at home.
    # if positive, assume that the dah remains the same (only home values are missing)
    q1[0<M &M<1]- (q1_miss[0<M &M<1] + true_y1[0<M &M<1])
    
    subtracters <- which(q1[0<M &M<1]- (q1_miss[0<M &M<1] + true_y1[0<M &M<1]) < 0)
    values <- (q1[0<M &M<1]- (q1_miss[0<M &M<1] + true_y1[0<M &M<1]))[subtracters]
    
    true_y1[0<M &M<1][subtracters] <-  true_y1[0<M &M<1][subtracters] + values
    
    y1_obs <- true_y1
    
  }else{
 
  
  #observed partial data is hypergeometric distribution,
  #draw q1_obs values from q1 trials (last argument) where there are
  #true_y1 successes (second argument) and q1-true_y1 failures (third argument) from a total of q1 (first argument)
  y1_obs <- rhyper(q1, true_y1, q1-true_y1, q1_obs)
  
  }
  
  boot_dat_new$y1_obs <- y1_obs
  boot_dat_new$bd <- q1
  
  
  #if there are deaths amongst thoose who have missing data 
  
  #1. make y1 missing for all deaths 
  boot_dat_new$y1[boot_dat_new$death==TRUE ] <- NA
  
  #make dah missing for deaths which are missing (for complete cases)
  boot_dat_new$dah[boot_dat_new$death==TRUE &M>0 ] <- NA

  
  boot_dat_new$dah_derive_death <- boot_dat_new$dah
  boot_dat_new$dah_derive_death[boot_dat_new$death==TRUE] = 0  #derive dah if death occurred (for complete cases derived)
  
  
  return(boot_dat_new)
}


