# Randomization inference with general prediction models

**Rui Wang and Kwun Chuen Gary Chan**

This repository contains the R code and data for the numerical studies in Sections 6.1 and 6.2. The simulations compare Fisher randomization tests for the weak null of zero average treatment effect under complete randomization.

**You can reproduce Tables 1–3 using R alone.** The synthetic population and both arm-specific predictions are included. Python and access to a language model are unnecessary for the reported analyses.

## Getting started

Run all commands from the **repository root**, the directory containing [functions.R](functions.R) and both simulation scripts.

### 1. Set the project directory

Before running Table 3, open [simulation_synthetic_100.R](simulation_synthetic_100.R#L5) and check the assignment to `project_dir` near line 5. If it uses a machine-specific path beginning with `path.expand(...)`, replace the entire assignment with the following line and save the script.

```r
project_dir <- getwd()
```

This makes the script read the functions and data from the current working directory and write the results there. An old path can silently load a different copy of the data or functions if that directory exists. In RStudio, set the working directory to the repository root before sourcing either script.

### 2. Install the R dependencies

Run once in R for Tables 1 and 2. Table 3 uses only packages bundled with R.

```r
install.packages(c("ranger", "foreach", "doSNOW"))
```

The reference environment for the code checks used R 4.4.2, `ranger` 0.17.0, `foreach` 1.5.2, and `doSNOW` 1.0.20. Both scripts save R session information with their results.

### 3. Run the analyses

Run either command independently in a terminal from the repository root.

```sh
# Tables 1 and 2
Rscript simulation_forest_parallel.R

# Table 3
Rscript simulation_synthetic_100.R
```

Both studies use 1,000 randomized assignments, 4,000 permutations per assignment, and two-sided tests at the 5% level. Permutation p-values include the Monte Carlo +1 correction. The scripts set seeds internally.

Full runs are computationally intensive. Adjust `n_cores` near the top of each script to match your machine. The external-prediction study defaults to 10 workers. The synthetic study defaults to 12 workers and runs sequentially on Windows or when `n_cores = 1`. For a quick check, reduce `n_sim` and the permutation count (`n_permutations` or `B`) in a separate copy. Restore the defaults for the reported results. Rerunning a script overwrites output files with the same names.

## Reading the results

The scripts create their output directories automatically. The CSV files store rejection rates as proportions. Multiply by 100 to compare them with the percentages in the paper.

| Paper | Summary file | Rows and columns to use |
| --- | --- | --- |
| Table 1 · Type I error | `simulation_results_1/rejection_rates.csv` | Select `tau_bar == 0`. Use `reject_permutation` and `reject_normal`. |
| Table 2 · Power | `simulation_results_1/rejection_rates.csv` | Select `tau_bar` equal to 0.1 or 0.2. Use `reject_permutation`. |
| Table 3 · Synthetic trial | `simulation_results_2/simulation_synthetic_100_rejection_rates.csv` | Select `analysis == "original"`. Use `rejection_rate`. |

### Tables 1 and 2 · External predictions

[simulation_forest_parallel.R](simulation_forest_parallel.R) uses `data_gen_1()` in [functions.R](functions.R) to generate a trial of size 100, 300, or 500 and an external observational sample of size 1,000 for each trial size. Within each scenario, the script fits separate linear regressions and random forests in the two external treatment arms. The trial predictions remain fixed across assignments and permutations.

The `prediction` values are `none`, `external_lm`, and `external_rf`. For the unadjusted Neyman row, select `prediction == "none"` and `method == "GB"`. The method `min_GB_CR` corresponds to Minimum. Table 2 combines CR and EIF because their permutation p-values agree in this balanced design.

The output directory also contains the generated populations, assignment matrices, scenario-specific results, pooled repetition-level results in `simulation_results.csv`, and settings in `settings.rds`.

### Table 3 · Synthetic trial with language model predictions

[simulation_synthetic_100.R](simulation_synthetic_100.R) uses the **first 100 rows in their original order** from [dat_synthetic_with_prediction.csv](dat_synthetic_with_prediction.csv). Each assignment allocates 50 participants to each arm. The file contains 400 synthetic participants. Keep the row order unchanged.

The script runs five outcome pairs. Only `original` (`Y0`, `Y1`) contributes to Table 3. The four additional pairs (`rho_25`, `rho_50`, `rho_75`, and `rho_100`) use the same assignments and frozen predictions. Do not pool these scenarios.

Check the fixed population in R before running the simulations.

```r
d <- read.csv("dat_synthetic_with_prediction.csv")[1:100, ]
stopifnot(!anyNA(d[c("Y0", "Y1", "Y0_pred", "Y1_pred")]))
with(d, round(c(ATE = mean(Y1 - Y0),
                SD_effect = sd(Y1 - Y0),
                SD_predicted_effect = sd(Y1_pred - Y0_pred)), 3))
# ATE 63.422, SD_effect 134.060, SD_predicted_effect 10.593
```

After the run, extract the seven Table 3 rates in R.

```r
rates <- read.csv("simulation_results_2/simulation_synthetic_100_rejection_rates.csv")
tab3 <- subset(rates, analysis == "original")
stopifnot(nrow(tab3) == 7L)
data.frame(method = tab3$method, percent = round(100 * tab3$rejection_rate, 1))
```

The repetition-level CSV and RDS files in `simulation_results_2/` include estimates, standard errors, test statistics, p-values, and Lin regression rank diagnostics. The script records these diagnostics on every method row. Filter to `method == "Lin_HC0"` within the original scenario before summing the counts. The saved files omit the individual permutation statistics needed to reconstruct permutation critical values.

## Statistical implementation

[functions.R](functions.R) implements the prediction-adjusted tests in `FRT_AIPW()` and the fully interacted Lin regression with HC0 standard errors in `FRT_linear()`.

- Calibration uses an intercept and the two arm-specific predictions. The code retains linearly independent columns. Calibrated GB and calibrated CR refit the calibration regressions under each permutation. Calibrated minimum freezes the observed calibration fits and recomputes the smaller standard error under each permutation.
- Lin's regression excludes `hemo`, `oprior`, and `zprior` because of limited variation. It treats `karnof` as numeric. For rank-deficient fits, QR decomposition identifies redundant columns while retaining the intercept and treatment indicator.

## Optional synthetic data generation

[generate_synthetic_data.py](generate_synthetic_data.py) uses [ACTG175.csv](ACTG175.csv), drawn from the R package [speff2trial](https://cran.r-project.org/package=speff2trial) (version 1.0.5). It restricts the training sample to zidovudine alone (arm 0) and zidovudine plus didanosine (arm 1). Two Wasserstein generative adversarial networks generate baseline covariates and conditional follow-up CD4 counts. The script uses seed 123 and trains each network for 1,000 epochs on the CPU.

To run the generator in a Python environment with Git installed, use the following commands.

```sh
python3 -m pip install numpy pandas torch
python3 -m pip install git+https://github.com/gsbDBI/ds-wgan@ee7fa679dfda852cdb04cef211f2370599e657b6
python3 generate_synthetic_data.py
```

The generator writes `dat_synthetic.csv` (covariates and potential outcomes) and `dat_synthetic_X_only.csv` (identifiers and covariates). It does not generate the language model predictions or the four additional outcome pairs. Retraining may produce different synthetic values across software environments.

### Prediction protocol

[prompt.md](prompt.md) contains the instructions used to obtain zero-shot predictions from GPT-6 Astra for the CD4 count at 20 ± 5 weeks. The prediction inputs are the 15 synthetic baseline covariates. The generated potential outcomes are withheld.

To repeat the prediction step, prepare the covariate-only data as an Excel workbook, using `id` as `row_id` for matching. Preserve the original order and verify one output row per identifier. The two prediction columns are `Y0_pred` for arm 0 and `Y1_pred` for arm 1. New model calls may return different values. Use the supplied predictions in `dat_synthetic_with_prediction.csv` to reproduce the paper.
