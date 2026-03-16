# Project: NOTACS missing DAH90 project 
# Script Purpose: this R script runs the simulation on an HPC 
# Author: Mia Tackney 
# Date: 2026-03-16
# GitHub: https://github.com/mst1g15/Missing_DAH


#load libraries and scripts-----------------------------------------------------
source("00_init.R")
source("01_DGM.R")
source("01_MGM.R")
source("01_MI_wrapper.R")
source("01_impute_binomial.R")
source("02_simulation_wrapper.R")


#load data----------------------------------------------------------------------
#for GitHub - note that the covariates here are not realistic; it is simply synthetic
#data to allow reproducibility of the code

source("00_initialise_synthetic_covariates.R")

#load beta_parset, id.parset, id.modelpart--------------------------------------
load("GitHub_Data/model_parts_GitHub.RData")

#parameter values---------------------------------------------------------------
protocol=4
u=90


#treatment effect settings-----------------------------------------------------
#alternative as in the interim 
beta_alternative <- beta_parset

#null: set all treatment effects to zero
beta_null <- beta_parset 
beta_null$y0star_mu["condition_ittHFNO"]=0
beta_null$y0star_mu["condition_ittHFNO:bmi2high"]=0
beta_null$y0star_sigma["condition_ittHFNO"]=0
beta_null$y0star_sigma["condition_ittHFNO:bmi2high"]=0
beta_null$y1_sigma["condition_ittHFNO"]=0

beta_mech <- list(
  "Null" = beta_null,
  "Alternative" = beta_alternative
)

#all settings
sim_table <- expand.grid(miss_mech=c("MCAR", "MAR_Age","MAR_Age_low", "MAR_Age_mid", 
                                     "MAR_Age_high",
                                     "MAR_Sex", "MAR_Age_Sex",
                                     "MNAR_Age"), 
                         betas=c("Null", "Alternative"))


set.seed(1000)

nsim=10000

task_id <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))
print(task_id)

#run simulation for one setting------------------------------------------------
result <-  run_sim(alphas=sim_table$miss_mech[task_id], betas=sim_table$betas[task_id], 
                   aliveonly=FALSE, exact=FALSE, nsim, nsamp=1280, save_imp=FALSE)


saveRDS(result, paste0("Output/result", task_id, ".RDS"))

#only if save_imp==TRUE
#saveRDS(result[[1]], paste0("Output/result", task_id, ".RDS"))
#saveRDS(result[[2]], paste0("Output/result_imp", task_id, ".RDS"))



