# Project: NOTACS missing DAH90 project 
# Script Purpose: create synthetic covariate values, load model-related objects
# Author: Mia Tackney 
# Date: 2026-03-16
# GitHub: https://github.com/mst1g15/Missing_DAH

# The original simulation study was run using bootstrap resamples of covariate
# values from a subset of the interim analysis for the NOTACS trial. These covariate 
# values are not publicly available. To allow reproducibility and testing of code, 
# we generate set of synthetic covariate values. 

# The synthetic covariates are generated independently; realistically, there 
# would be correlations between the covariates.

#generate.id patient------------------------------------------------------------
#this is a data frame containing key covariate values 

id.patient <- data.frame(
  id=1:200, 
  sex = sample(c("Male", "Female"), 200, prob=c(0.6, 0.4), replace=T), 
  country=sample(c("UK", "Australia", "New Zealand"), 200, prob=c(0.7, 0.15, 0.15), replace=T), 
  bmi2=sample(c("low", "high"), 200, prob=c(0.5, 0.5), replace=T), 
  age2=sample(c("51- yo", "51+ yo"), 200, prob=c(0.1, 0.9), replace=T), 
  alive=sample(c("FALSE", "TRUE"), 200, prob=c(0.01, 0.99), replace=T),
  condition_itt=sample(c("Standard", "HFNO"), 200, prob=c(0.5, 0.5), replace=T), 
  y0star=0,     #leave these with zero - will be filled with meaningful values in 01_DGM.R
  extended=0)   #leave these with zero - will be filled with meaningful values in 01_DGM.R

#Convert all variables to factors 
cols_to_factor <- c("sex", "country", "bmi2", "age2", "alive", "condition_itt")
id.patient[cols_to_factor] <- lapply(id.patient[cols_to_factor], as.factor)
#set reference level 
id.patient$country  <- relevel(id.patient$country, ref = "UK")
id.patient$sex <- relevel(id.patient$sex, ref = "Male")
id.patient$bmi2 <- relevel(id.patient$bmi2, ref = "low")
id.patient$condition_itt <- relevel(id.patient$condition_itt, ref = "Standard")

#create X_parset-------------------------------------------------------------------
#this contains a number of model matrices 

death_mu <- model.matrix(~1, data=id.patient)
y0star_mu <-  model.matrix(~country + sex + age2 + condition_itt+bmi2+condition_itt*bmi2, data=id.patient)
y0star_sigma<-  model.matrix(~country + sex + condition_itt+bmi2+condition_itt*bmi2, data=id.patient)
y0star_nu <- model.matrix(~1, data=id.patient)
y1_mu <- model.matrix(~1 + y0star, data=id.patient)
y1_sigma <- model.matrix(~1+condition_itt + extended, data=id.patient) 
y1_nu<- model.matrix(~1 + country + extended, data=id.patient) 

#save all into a list 
X_parset <- list(death_mu=death_mu, 
                 y0star_mu=y0star_mu, 
                 y0star_sigma=y0star_sigma, 
                 y0star_nu=y0star_nu, 
                 y1_mu=y1_mu, 
                 y1_sigma=y1_sigma, 
                 y1_nu=y1_nu)


