# Handling Missing Data in the DAH outcome

Welcome! This repository contains R scripts to run a simulation study to compare methods for handling missing data in the DAH outcome. 

## Preliminaries

The covariate data used in the simulation study were from a subset of the NOTACS interim analysis and are not publicly available. 

To facilitate reproducibility and code verification, we have provided code to generate a synthetic covariate dataset with identical structure. Note that these covariates are generated independently, so may not be a realistic (provided simply to facilitate running/testing of code).

## Model by Yuan et al. 

We generate DAH90 outcomes given covariates and treatment assignment via the model provided by Yuan et al. Objects required to run the model are contained in model_parts_GitHub.RData: 
- `id.parset` and `id.modelpart` contain objects that describe the model; 
- `beta_parset` contains model parameters (obtained via a model fitting procedure for the subset of the interim data);

## Code for simulation 

The repository contains the following R scripts: 

- `00_init.R` loads packages.

- `01_initialise_synthetic_covariates.R` creates synthetic covariates to allow running/testing the code.

- `01_DGM.R` contains a function for the data generating mechanism to create complete datasets.

- `01_MGM.R` contains a function to induces missingness according to different missing data mechanisms.

- `01_MI_wrapper_prob_index.R` contains functions to conduct Multiple Imputation with the Probability Index as the estimand.

- `02_simulation_wrapper.R` contains a function to run one repetition of the simulation study. 

- `03_run_sim_GitHub.R` demonstrates how to run the simulation on the HPC.

# Results
- Result file from the simulations are too large to upload but can be provided upon request.
  
- `04_plot_results.R` provides code to produce results tables and plots.

# Contact

Please contact Mia.Tackney@mrc-bsu.cam.ac.uk for any queries/comments.
