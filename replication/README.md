# Replication files

Code for the simulation study and the empirical application in Otto & Winter, *Functional factor regression with an application to electricity price curve modeling*.

| File | Reproduces | Output folder |
|---|---|---|
| `Simulation_Coverage_Table.R` | Table: bias and pointwise coverage rates | `FFR_sim_results/` |
| `Simulation_PCA_Bias_Table.R` | Table: bias of the FFR and PCA slope estimators | `sim_results2/` |
| `Simulation_ED_Figure.R` | Figure: eigenvalue difference test | `ED_sim_results/` |
| `Application_Inference.R` | Application: table of factor numbers, coefficient surfaces, confidence regions, p-values and sample curves | `Application_results/` |
| `Application_Forecast.R` | Application: table of one-day-ahead rolling-window forecast accuracy (FFR, LASSO, expert and naive model; DE, NP and PJM markets) | `Forecast_results/` |

## Usage

Run each script with this folder as the working directory, e.g. `Rscript Application_Inference.R`. The scripts are independent of each other.

- The simulation scripts use base R only. They run in parallel, store finished jobs in their output folder and resume from there if interrupted.
- `Application_Inference.R` requires the `ffr` package: `devtools::install_github("luiswn/ffr")`. Set `tune_gamma <- TRUE` to repeat the cross-validation of the tuning parameter.
- `Application_Forecast.R` requires `ffr` and `glmnet` and runs in parallel.

## Data

The application uses the German (EPEX-DE), Nord Pool and PJM data sets of Lago et al. (2021), which are downloaded automatically from [Zenodo](https://zenodo.org/records/4624805).

Lago, J., Marcjasz, G., De Schutter, B., & Weron, R. (2021). Forecasting day-ahead electricity prices: A review of state-of-the-art algorithms, best practices and an open-access benchmark. *Applied Energy*, 293, 116983.
