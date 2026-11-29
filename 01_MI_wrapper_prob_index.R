# Project: NOTACS missing DAH90 project 
# Script Purpose: this R script contains functions to perform Multiple Imputation  
# Author: Mia Tackney 
# Date: 29th November 2026
# GitHub: https://github.com/mst1g15/Missing_DAH


#extract key results from Mann-Whitney-Wilcoxon test----------------------------
wmw_summary <- function(y, treat,  exact) {
  #y: vector of outcomes
  #treat: vector of treatment assignment
  #exact: set to TRUE for exact computation of p-value (only possible with small sample size)
  
  treat <- as.factor(treat)
  
  n1 <- sum(treat==0)     # control
  n2 <- sum(treat==1)     # treatment
  N=n1+n2
  
  # CHANGED: hash-based tie counts instead of table(y), which builds a factor
  # (as.character on all N values) on every call
  ties <- tabulate(match(y, unique(y)))
  ties <- ties[ties > 1]
  
  # Fast integer math without S3 dispatch
  tie_term <- sum(ties * (ties - 1) * (ties + 1)) / (N * (N - 1))
  var_U <- (n1 * n2 / 12) * (N + 1 - tie_term)
  var_theta <- var_U / (n1 * n2)^2
  

  # Standard rank function (fast sort)
  R_all <- rank(y, ties.method = "average")
  r0    <- rank(y[treat == 0], ties.method = "average")
  r1    <- rank(y[treat == 1], ties.method = "average")
  
  # Placement scores
  P1 <- (R_all[treat == 1] - r1) / n1
  P0 <- (n2 - (R_all[treat == 0] - r0)) / n2
  
  # Closed-form variance (no exact permutations needed!)
  var_placement_theta <- var(P1) / n2 + var(P0) / n1
  # wilcox.test called with (x, y). R returns HL = median(y - x)
  wt <- wilcox.test(y~treat, exact = FALSE)
  
  U <- as.numeric(wt$statistic)             # Mann-Whitney U statistic
  theta_hat <- 1-U / (n1 * n2)                # P(control < treatment) + 0.5 P(equal)
  median_diff <- median(y[treat==1]) - median(y[treat==0])      # treatment - control
  pval <- wt$p.value
  
  if(exact==TRUE){
  
  wt_exact <- wilcox_test(y~treat, distribution="exact")
  
  W_exact <- statistic(wt_exact, type = "linear")
  U_exact  <- W_exact - n1 * (n1 + 1) / 2               # Mann-Whitney U for X (control)
  theta_hat_exact <- U_exact / (n1 * n2)  
  pval_exact <- pvalue(wt_exact)
  
  }
  
  if(exact==FALSE){
    results <- data.frame(
      U = U,
      theta = theta_hat,
      var_theta=var_theta,
      var_placement_theta=var_placement_theta,
      median_diff = median_diff,
      p = pval
    )
    
  }else{
    results <- data.frame(
      W = W,
      U = U,
      theta = theta_hat,
      median_diff = median_diff,
      ties=ties,
      p = pval, 
      W_exact = W_exact,
      U_exact = U_exact,
      theta_exact = theta_hat_exact,
      p_exact = pval_exact
    )
    
  }
  
  return(results)
}


#main function: conduct Multiple Imputation-----------------------------------------

MI_wrapper <- function(miss_dat_0, miss_dat_1, vars, death_var, method="pmm", m=35, exact, true_miss, component=FALSE, save_imp=FALSE,...){ 
  #miss_dat_0: dataset for treatment assignment 0 (impute separately by arm)
  #miss_dat_1: dataset for treatment assignment 1 (impute separately by arm)
  #vars: variables to include in imputation model (vector of characters)
  #death_var: variable indicating death
  #method: imputation approach, either "pmm" or "norm" or "binomial" (for the bespoke approach)
  #m: number of imputations (set to 35)
  #exact: set to TRUE if the p-value should be computed exactly in the Mann-Whitney-Wilcoxon test 
  #true_miss: true values, useful if save_imp=TRUE
  #component: set to TRUE for component-wise imputation, set to FALSE for composite-wise imputaiton 
  #save_imp: set to TRUE to save all imputations (for example for diagnostic plots)
  
  
  
  
  # Create predictor matrix manually
  pred0 <- make.predictorMatrix(miss_dat_0[, vars])
  pred0["id", ] <- 0    # id is not imputed
  pred0[, "id"] <- 0    # id not used to predict others
  
  # Now run mice once, using the customized predictor matrix
  imp_0 <- mice(
    miss_dat_0[, vars],
    m = m,
    maxit = 1,
    method = method,
    predictorMatrix = pred0,
    print = FALSE, ...
  )
  
  
  # Create predictor matrix manually
  pred1 <- make.predictorMatrix(miss_dat_1[, vars])
  pred1["id", ] <- 0    # id is not imputed
  pred1[, "id"] <- 0    # id not used to predict others
  
  
  # Now run mice once, using the customized predictor matrix
  imp_1 <- mice(
    miss_dat_1[, vars],
    m = m,
    maxit = 1,
    method = method,
    predictorMatrix = pred1,
    print = FALSE, ...
  )
  
  #to store imputations 
  imputed_0 <- complete(imp_0, "long", include="T")
  imputed_0$condition_ittHFNO =  0
  #imputed_0$id <- rep(miss_dat_0$id, m+1)
  imputed_1 <- complete(imp_1, "long", include="T")
  imputed_1$condition_ittHFNO = 1
  #imputed_d$id <- rep(miss_dat_d$id, m+1)
  
  alldat <- rbind(imputed_0, imputed_1)
  
  #reconstruct DAH()
  if(component==TRUE){
    
    alldat$dah <- 90-alldat$y0-alldat$y1
    
  }
  
 
  # for each m, conduct the test and store results 
  imp_results <- data.frame()
  
  for (mval in 1:m){
    
    MI_dat <- alldat %>% filter(.imp==mval)
    #derive death:this bug was fixed 
    MI_dat$dah[MI_dat[[death_var]] == 1] <- 0
    
    MI_test_result <- wmw_summary(MI_dat$dah, MI_dat$condition_ittHFNO, exact)
    imp_results <- rbind(imp_results, MI_test_result)
    
  }
  
  
  # median p-value summary 
  median_val <- median(imp_results$p)
  median_identify <- which.min(abs(imp_results$p - median_val)) # in case there are more than one match
  median_results <- imp_results[median_identify, , drop = FALSE]
  
  # Rubin's Rules for pooling Probability Index
  
  null_val <- 0.5
  
  # Select exact column produced by wmw_summary
  theta_col <- if (exact) "theta_exact" else "theta"
  q_i <- imp_results[[theta_col]]
  u_i <- imp_results$var_theta
  u_placement_i <- imp_results$var_placement_theta
  
  
  # Calculate arm sizes (n1, n2) and asymptotic within-imputation variance (u_i)
  #n1 <- sum(alldat$condition_ittHFNO == 0) / (m + 1)
  #n2 <- sum(alldat$condition_ittHFNO == 1) / (m + 1)
  #u_i <- (n1 + n2 + 1) / (12 * n1 * n2) this does not account for ties 
  
  
  # Rubin's Pooling
  q_bar <- mean(q_i)                                # Pooled Probability Index
  w_var <- mean(u_i)                                       # Within-imputation variance
  b_var <- var(q_i)                                 # Between-imputation variance
  t_var <- w_var + (1 + 1/m) * b_var                # Total variance
  se_pooled <- sqrt(t_var)                          # Pooled SE
  
  # Degrees of freedom & Hypothesis test (H0: theta = 0.5)
  df <- if (b_var > 0) (m - 1) * (1 + w_var / ((1 + 1/m) * b_var))^2 else Inf
  t_stat <- (q_bar - 0.5) / se_pooled
  
  #Rubin's Pooling with Brunner-Munzel Placement variance 
  
  w_placement_var <- mean(u_placement_i)
  t_placement_var     <- w_placement_var + (1 + 1/m) * b_var
  se_placement_pooled <- sqrt(t_placement_var)
  
  df_placement <- if (b_var > 0) (m - 1) * (1 + w_placement_var / ((1 + 1/m) * b_var))^2 else Inf
  t_stat_placement <- (q_bar - 0.5) / se_placement_pooled
  
  
  rubin_summary <- data.frame(
    pi_pooled     = q_bar,
    se_pooled     = se_pooled,
    b_variance    = b_var,
    w_variance    = w_var,
    t_stat        = t_stat,
    df            = df,
    p_value_rubin = 2 * pt(-abs(t_stat), df = df),
    ci_lower_95   = q_bar - qt(0.975, df = df) * se_pooled,
    ci_upper_95   = q_bar + qt(0.975, df = df) * se_pooled,
    
    # Nonparametric Placement (H1) Variance Metrics
    w_placement_variance    = w_placement_var,
    se_placement_pooled     = se_placement_pooled,
    t_stat_placement        = t_stat_placement,
    df_placement            = df_placement,
    p_value_rubin_placement = 2 * pt(-abs(t_stat_placement), df = df_placement),
    ci_lower_95_placement   = q_bar - qt(0.975, df = df_placement) * se_placement_pooled,
    ci_upper_95_placement   = q_bar + qt(0.975, df = df_placement) * se_placement_pooled
  )
  
  # Combine median results and Rubin's pooled results into a single table
  results <- cbind(median_results, rubin_summary)
  
  if (save_imp == TRUE) {
    misstable <- alldat %>% 
      left_join(true_miss, by = "id") %>% 
      filter(.imp != 0 & miss == 1) %>%
      mutate(diff = true - dah) %>% 
      dplyr::select(id, condition_ittHFNO, diff)
  } else {
    misstable <- NULL
  }
  return(list(results, misstable))
}





#function to perform MI with binomial outcomes -----------------------------------
MI_partial_wrapper <- function(miss_dat_partial, vars,  death_var, exact, true_miss, m=35, save_imp=FALSE){ 
  
  

  #imputation - separately by arm 
  data0 <- miss_dat_partial %>% filter(condition_ittHFNO==0)
  
  data0 <- data0[, c("y1", "bd", "patient_id", "y0", vars)] 
  # Predictor matrix and method
  meth <- make.method(data0)
  meth["y1"] <- "binomial_perrow"
  
  pred0 <- make.predictorMatrix(data0)
  pred0["y1", "bd"] <- 0 
  pred0["y1", "patient_id"] <- 0 
  
  # Run mice with custom imputer
  
  
  imp_0 <- mice(
    data0,
    method = meth,          
    predictorMatrix = pred0,
    m = m,
    maxit = 1,
    bd_var = data0$bd, print=FALSE
  )
  
  
  #imputation - separately by arm 
  data1 <- miss_dat_partial %>% filter(condition_ittHFNO==1)
  
  data1 <- data1[, c("y1","bd", "patient_id", "y0", vars)] 
  # Predictor matrix and method
  meth <- make.method(data1)
  meth["y1"] <- "binomial_perrow"
  
  pred1 <- make.predictorMatrix(data1)
  pred1["y1", "bd"] <- 0 
  pred1["y1", "patient_id"] <- 0 
  
  # Run mice with custom imputer
  
  
  imp_1 <- mice(
    data1,
    method = meth,          
    predictorMatrix = pred1,
    m = m,
    maxit = 1,
    bd_var = data1$bd, print=FALSE
  )
  
 
  #to store imputations 
  imputed_0 <- complete(imp_0, "long", include="T")
  imputed_0$condition_ittHFNO =  0
  #imputed_0$id <- rep(miss_dat_0$id, m+1)
  imputed_1 <- complete(imp_1, "long", include="T")
  imputed_1$condition_ittHFNO = 1
  #imputed_d$id <- rep(miss_dat_d$id, m+1)
  
  alldat <- rbind(imputed_0, imputed_1)
  miss_dat_partial$ismiss <- is.na(miss_dat_partial$y1)
  alldat <- alldat %>% left_join(miss_dat_partial %>% dplyr::select(patient_id, y1_obs, ismiss), by="patient_id")
  
  alldat$dah <- 90-alldat$y0-ifelse(alldat$ismiss==TRUE, alldat$y1_obs, 0)-alldat$y1
  
  
  #plot which compares true values to imputed values 
  #plot_mis_dat <- rbind(miss_true, alldat %>% select(id, dah90, .imp) %>% filter(id %in% miss_true$id) %>% filter(.imp !=0))
  
  #ggplot(plot_mis_dat %>% filter (.imp < 5), aes(x =id, y = dah90)) +
  #geom_point() +
  #geom_point(data = alldat, aes(x = 0, y = dah90), color = "red", alpha = 0.5) +
  #labs(title = paste0("sim=", i), x = "Imputation Number", y = "Variable Value") +
  #facet_wrap(~.imp, ncol=1)
  
  
  
  # for each m, conduct the test and store results 
  imp_results <- data.frame()
  for (mval in 1:m){
    
    MI_dat <- alldat %>% filter(.imp==mval)
    

      #derive death
      MI_dat$dah[MI_dat[[death_var]] == 1] <- 0
      
      MI_test_result <- wmw_summary(MI_dat$dah, MI_dat$condition_ittHFNO, exact )
      
    
    
    imp_results <- rbind(imp_results, MI_test_result)
    
    
  }
  
  
  median_val <- median(imp_results$p)
  median_identify <- which(imp_results$p==median(imp_results$p))
  results <- imp_results[median_identify,]
  
  if(save_imp==TRUE){
     misstable <- alldat %>% left_join(true_miss, by=c("patient_id"="id")) %>% filter(.imp!=0 & miss==1) %>%
    mutate(diff=true-dah)  %>% select(patient_id, condition_ittHFNO, diff) %>% rename(id=patient_id)
  }else{
    misstable <- NULL
  }
  
  return(list(results, misstable))
  
  
}


