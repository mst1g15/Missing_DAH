# Handling Missing Data in the DAH outcome

Welcome! This repository contains R scripts to run simulation studies to compare methods for handling missing data in the DAH outcome. 

## Preliminaries

The covariate data used in the simulation study were from a subset of the NOTACS interim analysis and are not publicly available. 

To facilitate reproducibility and code verification, code to generate a synthetic covariate dataset with identical structure is provided.

## Model by Yuan et al 

We generate DAH90 outcomes given the covariates and treatment assignment via the model provided by Yuan et al. Objects required to run the model are contained in model_parts_GitHub.RData

## Code for simulation 

The repository contains the following R scripts: 

- `00_init.R` loads packages and settings.

- `01_initialise_synthetic_covariates.R` creates synthetic covariates to run the simulation

- `01_DGM.R` contains a function for the data generating mechanism (creates complete datasets)

- `01_MGM.R` contains a function which induces missingness. 

- `01_MI_wrapper.R` contains functions which handles missingness with Multiple Imputation

- `02_simulation_wraooer.R` contains a function to run the simulatino study 

- `03_run_sim_GitHub.R` demonstrates how to run the simulation on the HPC 

# Results
- `04_plot_results.R` provides code to produce results tables and plots.

# Contact

Please contact Mia.Tackney@mrc-bsu.cam.ac.uk for any queries/comments.
