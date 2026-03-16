# Handling Missing Data in the DAH outcome

Welcome! This repository contains R scripts to run simulation studies to compare methods for handling missing data in the DAH outcome. 

## Preliminaries

The covariate data used in this analysis were derived from a subset of the NOTACS interim analysis and are not publicly available. To facilitate reproducibility and code verification, a synthetic dataset with an identical structure is provided in the accompanying repository.

The synthetic dataset is provided in xxxx. 

## Model by Yuan et al 

We generate DAH90 outcomes given the covariates and treatment assignment via the model provided by Yuan et al. The code to generate models and fixed parameter settings (derived from the interim analysis), are work by Yuan et al. 


## Code for simulation 

The repository contains the following R scripts: 

- `00_init.R` loads packages and settings.

- `01_generate_complete_data.R` contains a function for the data generating mechanism

- `01_simulate_missing_data.R` contains a function which induces missingness

- `02_impute_functions.R` contains a function which handles missingness with MICE using default and ML approaches 

- `03_simulation_function.R` contains the main wrapper function to run the simulation study 

- `04_run_sim.R` demonstrates how to run the simulation on the HPC 


## Results

Plots displaying results from the simulation studies are provided in the results folders: 

- Results_summarised contains plots presented in the main text of the paper and Supplementary File 2.

- Results_Single_Covariate and Results_Interactions contains plots with detailed results. 


Please contact Mia.Tackney@mrc-bsu.cam.ac.uk for any queries/comments.
