# Project: NOTACS missing DAH90 project 
# Script Purpose: this R script contains functions to generate simulated DAH90 outcomes
# Author: Mia Tackney 
# Date: 29th November 2026
# GitHub: https://github.com/mst1g15/Missing_DAH


#quick check on treatment groups--------------------------------------------------
#Below (commented out) is a test on the real data from the subset of the interim data
# to check that the two treatment groups have similar distributions of covariate values. 

#id.patient$combo <- interaction(id.patient$sex, 
#                                id.patient$age2, 
#                                id.patient$bmi2, 
#                                id.patient$country, 
#                                drop = TRUE)
#table(id.patient$combo, id.patient$condition_itt)
#across are 24 combinations, of table shows that the two treatment groups
#have very similar numbers of individuals in each group 


#main function------------------------------------------------------------------
#this is adapted from Letao Yuan's code
simdah.fun = function(protocol=4, u=90, n.patient, id.modelpart, X_parset, beta_parset, 
                      boot=TRUE, full=FALSE, alive_only=TRUE, test_death5=FALSE){
  #protocol: number of mandatory days in hospital post-survery (4 in NOTACS)
  #u: length of follow-up period (90 in NOTACS)
  #n.patient: number of patients to be simulated
  #id.modelpart: object containing information on model for DAH90
  #X_parset: list containing model matrices for model for DAH90
  #beta_parset: list containing model parameters for model for DAH90
  #boot: set to TRUE to generate bootstrap samples of covariates
  #full: set to FALSE to return outcomes containing components and components 
  #      set to TRUE to return DAH90 only.
  #alive_only: set to TRUE if there are no deaths in the generated outcomes
  #            set to FALSE to allow deaths in generated outcomes
  #test_death5:set to TRUE for 5% of population to be deaths
  #            set to FALSE for 2% of population to be deaths. 

  ids_alive <- id.patient[id.patient$alive==TRUE,]
  
  #nrow(ids_alive) #198 patients alive
  
  if(boot==TRUE){
    #bootstrap covariates 
    
    tmt_assignment <- sample(c("Standard","HFNO"), n.patient, replace=TRUE)
    
    n_st <- sum( tmt_assignment=="Standard")
    n_hfno <- sum( tmt_assignment=="HFNO")
    
    #select ids at random from those assigned to Standard/HFNO in the subset of interim 
    new_ids_st=sample(ids_alive$id[ids_alive$condition_itt=="Standard"], n_st, replace=TRUE)
    new_ids_hfno=sample(ids_alive$id[ids_alive$condition_itt=="HFNO"], n_hfno, replace=TRUE)
    new_ids = c(new_ids_st, new_ids_hfno)
    
    
    if(alive_only==TRUE){
      beta_parset$death_mu=-Inf
    
    }

    #using model by Yuan et al, generate components and DAH90 outcomes
    
    death_mu <- matrix(X_parset$death_mu[new_ids, ])
    
    y0star_mu <- X_parset$y0star_mu[new_ids, ]  
    y0star_sigma <- X_parset$y0star_sigma[new_ids, ]
    y0star_nu <- matrix(X_parset$y0star_nu[new_ids, ])
    
    y1_mu <- X_parset$y1_mu[new_ids, ]
    y1_sigma <- X_parset$y1_sigma[new_ids, ]
    y1_nu <- X_parset$y1_nu[new_ids, ]
    
    
    X_parset_new  <- list(death_mu=death_mu, 
                     y0star_mu=y0star_mu, y0star_sigma=y0star_sigma, y0star_nu=y0star_nu, 
                     y1_mu=y1_mu, y1_sigma=y1_sigma, y1_nu=y1_nu)
  }else{
    #no bootstrap
    X_parset_new = X_parset
  }
  
  
  
  
  runif_modelpart = lapply(.list(id.modelpart),function(x,n){runif(n)},n=n.patient)
  # death 
  
  #purely to test impact of an increased proportion of deaths (from 2% to 5%)
  if (test_death5==TRUE){
    beta_parset$death_mu[1] <- -3.64774
  }
  
  death = runif_modelpart[["death"]] < .expit(X_parset_new[["death_mu"]]%*%beta_parset[["death_mu"]])
  # y0star and y0
  y0star = qZIPIG(runif_modelpart[["y0star"]], 
                  mu = exp(X_parset_new[["y0star_mu"]]%*%beta_parset[["y0star_mu"]]), 
                  sigma = exp(X_parset_new[["y0star_sigma"]]%*%beta_parset[["y0star_sigma"]]),
                  nu    = .expit(X_parset_new[["y0star_nu"]]%*%beta_parset[["y0star_nu"]]))
  y0 = y0star+protocol
  y0[y0>u] = u
  X_parset_new[[5]][,"y0star"]   = y0-protocol
  X_parset_new[[6]][,"extended"] = y0star>0
  X_parset_new[[7]][,"extended"] = y0star>0
  
  # y1
  y1 = qZABB(runif_modelpart[["y1"]],
             mu    = .expit(X_parset_new[["y1_mu"]]%*%beta_parset[["y1_mu"]]),
             sigma = exp(X_parset_new[["y1_sigma"]]%*%beta_parset[["y1_sigma"]]),
             nu    = .expit(X_parset_new[["y1_nu"]]%*%beta_parset[["y1_nu"]]),
             bd    = u-y0)
  # 
  dah = u-y0-y1
  dah[death] = 0
  # out
  
  
  id.patient <- id.patient %>% 
    mutate(sexFemale=ifelse(sex=="Female", 1, 0), 
           "age251"= ifelse(age2=="51+ yo", 1, 0),
           condition_ittHFNO= ifelse(condition_itt=="HFNO", 1, 0))
             
  
  
  #return dataset 
  if(!full){
    dah
  }else{
    list(dah=dah, death=death, y0=y0, y0star= y0star, y1 = y1, covar=id.patient[new_ids, c("sexFemale", "age251", "condition_ittHFNO")])
  }
  
}
