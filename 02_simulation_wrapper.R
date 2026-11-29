# Project: NOTACS missing DAH90 project 
# Script Purpose: this R script contains a function to execute one run of the simulation   
# Author: Mia Tackney 
#Date: 29th November 2026
# GitHub: https://github.com/mst1g15/Missing_DAH


run_sim <- function(alphas, betas, aliveonly, exact, nsim, nsamp, imp=35, save_imp, test_death5=FALSE){
  #alphas: a character for the missingness mechanism
  #betas: a character for null/alternative scenario
  #aliveonly: set to TRUE if there are no deaths
  #exact: set to TRUE if the p-value should be computed exactly
  #nsim: number of simulation repetitions
  #nsamp: number of trial participants simulated
  #save_imp: set to TRUE if all imputations are stored (for example for diagnostic plots)
  
  sim_results <- c()
  imp_results <- c()
  for (i in 1:nsim){
    
    boot_dat <- simdah.fun(protocol=4, u=90, n.patient=nsamp, 
                           id.modelpart=id.modelpart, X_parset=X_parset, beta_parset=beta_mech[[betas]], 
                           boot=TRUE, full=TRUE, alive_only=aliveonly, test_death5=test_death5)
    
    #true results--------------------------------------------------
    true_result <- wmw_summary(boot_dat$dah, boot_dat$covar[,"condition_ittHFNO"], exact)
    sim_results <- rbind(sim_results, data.frame(sim=i, miss=alphas, scenario=betas, method="Fully observed", true_result, 
                                                 pi_pooled = NA,
                                                 se_pooled = NA, b_variance = NA, w_variance = NA, t_stat = NA,
                                                 df = NA, p_value_rubin = NA, ci_lower_95 = NA, ci_upper_95 = NA, 
                                                 w_placement_variance=NA, se_placement_pooled=NA, 
                                                 t_stat_placement=NA, df_placement=NA,
                                                 p_value_rubin_placement=NA, ci_lower_95_placement=NA, 
                                                 ci_upper_95_placement=NA))
    
    
    #generate missingness----------------------------------------------------------
    boot_dat_miss <- generate_missing(boot_dat, alpha_param=alphas, nsamp=nsamp)
    
    miss_dat <- cbind(dah=boot_dat_miss$dah, dah_derive_death=boot_dat_miss$dah_derive_death, death=boot_dat_miss$death, y0=boot_dat_miss$y0, y1=boot_dat_miss$y1, 
                      boot_dat_miss$covar[,c("condition_ittHFNO", "sexFemale", "age251")])
    
    #results for complete cases------------------------------------------------------------
    cc_dat <- miss_dat%>% filter(!is.na(dah))
    result <- wmw_summary(cc_dat$dah, cc_dat$condition_ittHFNO, exact)
    
    #store results 
    sim_results <- rbind(sim_results, data.frame(sim=i, miss=alphas,scenario=betas, method="cc", result, pi_pooled = NA,
                                                 se_pooled = NA, b_variance = NA, w_variance = NA, t_stat = NA,
                                                 df = NA, p_value_rubin = NA, ci_lower_95 = NA, ci_upper_95 = NA, 
                                                 w_placement_variance=NA, se_placement_pooled=NA, 
                                                 t_stat_placement=NA, df_placement=NA,
                                                 p_value_rubin_placement=NA, ci_lower_95_placement=NA, 
                                                 ci_upper_95_placement=NA))
    
    #results for complete cases, death derived---------------------------------------------
    
    if(aliveonly==FALSE){
      cc_dat <- miss_dat%>% filter(!is.na(dah_derive_death))
      
      result <-  wmw_summary(cc_dat$dah_derive_death, cc_dat$condition_ittHFNO, exact)
      
      #store results 
      sim_results <- rbind(sim_results, data.frame(sim=i, miss=alphas,scenario=betas, method="cc_derived", result, 
                                              pi_pooled = NA,
                                                   se_pooled = NA, b_variance = NA, w_variance = NA, t_stat = NA,
                                                   df = NA, p_value_rubin = NA, ci_lower_95 = NA, ci_upper_95 = NA, 
                                              w_placement_variance=NA, se_placement_pooled=NA, 
                                              t_stat_placement=NA, df_placement=NA,
                                              p_value_rubin_placement=NA, ci_lower_95_placement=NA, 
                                              ci_upper_95_placement=NA))
      
    }
    
    if(alphas!="MCAR"){ #imputation only for MCAR
      
      #imputation - separately by arm -----------------------------------------------------------------------
      imp_0 <- miss_dat %>% filter(condition_ittHFNO==0)
      imp_0$id <- rownames((imp_0))
      imp_1 <- miss_dat %>%  filter(condition_ittHFNO==1)
      imp_1$id <- rownames((imp_1))
      
      true_miss = data.frame(id=rownames(miss_dat), true=boot_dat$dah, miss=is.na(miss_dat$dah))
      
      if(alphas=="MAR_Sex"){
        imp_vars=c("sexFemale")
      }else if(alphas=="MAR_Age_Sex"){
        imp_vars=c("sexFemale", "age251")
      }else{
        imp_vars=c("age251")  #MAR_Age, MNAR_Age.
      }
      
      #impute composite - with PMM donors=5
      results <- MI_wrapper(imp_0, imp_1, vars=c("dah", "id", imp_vars), death_var="death", method="pmm", m=imp, exact=exact, true_miss=true_miss, component=FALSE, save_imp)
      
      #store the median across M results 
      sim_results<- rbind(sim_results, data.frame(sim=i, miss=alphas, scenario=betas,method="MI_PMM_composite_5", results[[1]]))
      
      if(save_imp==TRUE){
        imp_results <- rbind(imp_results, data.frame(sim=i, miss=alphas, scenario=betas,method="MI_PMM_composite_5", results[[2]]))
      }
      
      #impute compostie - with PMM donors=10
      results <- MI_wrapper(imp_0, imp_1, vars=c("dah", "id", imp_vars),  death_var="death",method="pmm",  m=imp, exact=exact, true_miss=true_miss, component=FALSE, save_imp, donors=10)
      
      #store the median across M results 
      sim_results<- rbind(sim_results, data.frame(sim=i, miss=alphas, scenario=betas,method="MI_PMM_composite_10", results[[1]]))
      if(save_imp==TRUE){
        imp_results <- rbind(imp_results, data.frame(sim=i, miss=alphas, scenario=betas,method="MI_PMM_composite_10", results[[2]]))
      }
      
      
      #impute composite with "norm"
      results <- MI_wrapper(imp_0, imp_1, vars=c("dah", "id", imp_vars),  death_var="death", method="norm", m=imp, exact=exact, true_miss=true_miss, component=FALSE, save_imp)
      
      sim_results<- rbind(sim_results, data.frame(sim=i, miss=alphas,scenario=betas, method="MI_norm_composite", results[[1]]))
      if(save_imp==TRUE){
        imp_results <- rbind(imp_results, data.frame(sim=i, miss=alphas, scenario=betas,method="MI_norm_composite", results[[2]]))
      }
      #impute component 
      
      
      results <- MI_wrapper(imp_0, imp_1, vars=c("y0", "y1","id", imp_vars), death_var="death", method="pmm",  m=imp, exact=exact, true_miss=true_miss,component=TRUE, save_imp)
      
      sim_results<- rbind(sim_results, data.frame(sim=i, miss=alphas, scenario=betas,method="MI_PMM_component_5", results[[1]]))
      
      if(save_imp==TRUE){
        imp_results <- rbind(imp_results, data.frame(sim=i, miss=alphas, scenario=betas,method="MI_PMM_component_5", results[[2]]))
      }
      
      results <- MI_wrapper(imp_0, imp_1, vars=c("y0", "y1", "id", imp_vars), death_var="death", method="pmm",  m=imp, exact=exact, true_miss=true_miss,component=TRUE,save_imp, donors=10)
      
      sim_results<- rbind(sim_results, data.frame(sim=i, miss=alphas, scenario=betas,method="MI_PMM_component_10", results[[1]]))
      if(save_imp==TRUE){
        imp_results <- rbind(imp_results, data.frame(sim=i, miss=alphas, scenario=betas,method="MI_PMM_component_10", results[[2]]))
      }
      results <- MI_wrapper(imp_0, imp_1, vars=c("y0", "y1","id", imp_vars),  death_var="death", method="norm",  m=imp, exact=exact, true_miss=true_miss, component=TRUE, save_imp)
      
      sim_results<- rbind(sim_results, data.frame(sim=i, miss=alphas, scenario=betas,method="MI_norm_component", results[[1]]))
      if(save_imp==TRUE){
        imp_results <- rbind(imp_results, data.frame(sim=i, miss=alphas, scenario=betas,method="MI_norm_component", results[[2]]))
      }
      #impute partial component with binomial distribution 
      
      miss_dat_partial <- cbind(dah=boot_dat_miss$dah, y0=boot_dat_miss$y0, patient_id=rownames(miss_dat),
                                boot_dat_miss$covar %>% dplyr:: select(c("condition_ittHFNO", imp_vars)), 
                                y1=boot_dat_miss$y1, y1_obs=boot_dat_miss$y1_obs, bd=boot_dat_miss$bd)
      
      
      results <- MI_partial_wrapper(miss_dat_partial, vars=imp_vars,  death_var="death", exact=exact, true_miss=true_miss, m=imp, save_imp)
      
      
      sim_results<- rbind(sim_results, data.frame(sim=i, miss=alphas, scenario=betas,method="MI_partial", results[[1]], pi_pooled = NA,
                                                  se_pooled = NA, b_variance = NA, w_variance = NA, t_stat = NA,
                                                  df = NA, p_value_rubin = NA, ci_lower_95 = NA, ci_upper_95 = NA, 
                                                  w_placement_variance=NA, se_placement_pooled=NA, 
                                                  t_stat_placement=NA, df_placement=NA,
                                                  p_value_rubin_placement=NA, ci_lower_95_placement=NA, 
                                                  ci_upper_95_placement=NA))
      if(save_imp==TRUE){
        imp_results <- rbind(imp_results, data.frame(sim=i, miss=alphas, scenario=betas,method="MI_partial", results[[2]]))
      }
      
    }
    
  }
  
  
  if(save_imp==TRUE){
    return(list(sim_results, imp_results))
  }else{
    return(sim_results)
    
  }
  
}

