# Project: NOTACS missing DAH90 project 
# Script Purpose: this R script contains functions to impute binomial outcomes 
# Author: Mia Tackney 
# Date: 2026-03-16
# GitHub: https://github.com/mst1g15/Missing_DAH



#main function------------------------------------------------------------------
mice.impute.binomial_perrow <- function(y, ry, x, wy = NULL, bd_var,
                                        formula = ~ ., ...) {
  # y: observed counts (number of readmissions)
  # ry: logical vector indicating observed rows
  # x: predictor matrix
  # bd_var: vector of trials per row (denomiator)
  # formula: formula for logistic regression (default ~ . uses all predictors)
  
  # Build dataset
  dat <- data.frame(y = y, x, bd=bd_var)
  
  #Safety checks
  if (any(y[ry] > bd_var[ry], na.rm = TRUE)) stop("Some observed y exceed bd_var.")
  if (any(y[ry] < 0, na.rm = TRUE)) stop("Observed y contains negative counts.")
  if (!all(y[ry] == floor(y[ry]), na.rm = TRUE)) {
    warning("Observed y is not integer-valued; coercing to integer.")
    y <- as.integer(round(y))
    dat$y <- y
  }
  
  #Fit binomial GLM on the complete cases 
  fit <- glm(cbind(y, bd - y) ~ ., 
             family = binomial, 
             data = dat[ry, ])
  
  #identify missing rows
  mis_idx <- which(!ry)
  n_mis <- length(mis_idx)
  
  #if there are no missing values 
  if (n_mis == 0) return(numeric(0))
  
  #calculate predicted probability for each row with missing data 
  p_hat <- predict(fit, newdata = dat[mis_idx, ], type = "response")
  
  # impute using rbinom - draw from the predicted probability 
  y_imp <- rbinom(n_mis, size = bd_var[mis_idx], prob = p_hat)
  
  return(y_imp)
}
