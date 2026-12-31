# Randomization inference with general prediction models

**Rui Wang and Kwun Chuen Gary Chan**

This repository contains the R code and data for the numerical studies in Sections 6.1 and 6.2. The simulations compare Fisher randomization tests for the weak null of zero average treatment effect under complete randomization.

## Repository files

| File | Purpose | Used for |
| --- | --- | --- |
| [README.md](README.md) | Explains setup, data access, and how to reproduce the results. | All analyses |
| [functions.R](functions.R) | Defines the data generators, prediction-adjusted randomization tests, and Lin regression with HC0 standard errors. | Tables 1–3 |
| [simulation_forest_parallel.R](simulation_forest_parallel.R) | Compares unadjusted tests with tests using external linear regression and random forest predictions. | Tables 1–2 |
| [simulation_synthetic_100.R](simulation_synthetic_100.R) | Repeats treatment assignment for 100 synthetic participants. Select the `original` scenario for the paper. | Table 3 |
| [dat_synthetic_with_prediction.csv](dat_synthetic_with_prediction.csv) | Contains 400 synthetic profiles, potential outcomes, and frozen predictions. The analysis uses the first 100 rows. | Table 3 |
| [generate_synthetic_data.py](generate_synthetic_data.py) | Trains two Wasserstein generative adversarial networks on [ACTG175](#download-actg175) to generate synthetic covariates and potential outcomes. | Optional data generation |
| [prompt.md](prompt.md) | Records the prompt used to predict follow-up CD4 counts under both treatment regimens. | Prediction protocol |
| [.DS_Store](.DS_Store) | Stores macOS Finder display settings. | No analysis |

**You can reproduce Tables 1–3 using R alone.** The synthetic population and both arm-specific predictions are included. The original ACTG175 trial data are distributed separately through [speff2trial on CRAN](https://cran.r-project.org/package=speff2trial). [Download ACTG175](#download-actg175) only if you want to train the synthetic data generator. The table analyses require neither Python nor access to a language model.

## Getting started

Run all commands from the **repository root**, the directory containing both simulation scripts. Before running either script, confirm that `functions.R` is in the same directory. Both scripts source this file.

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

[simulation_forest_parallel.R](simulation_forest_parallel.R) uses `data_gen_1()` in `functions.R` to generate a trial of size 100, 300, or 500 and an external observational sample of size 1,000 for each trial size. Within each scenario, the script fits separate linear regressions and random forests in the two external treatment arms. The trial predictions remain fixed across assignments and permutations.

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

`functions.R` implements the prediction-adjusted tests in `FRT_AIPW()` and the fully interacted Lin regression with HC0 standard errors in `FRT_linear()`.

- Calibration uses an intercept and the two arm-specific predictions. The code retains linearly independent columns. Calibrated GB and calibrated CR refit the calibration regressions under each permutation. Calibrated minimum freezes the observed calibration fits and recomputes the smaller standard error under each permutation.
- Lin's regression excludes `hemo`, `oprior`, and `zprior` because of limited variation. It treats `karnof` as numeric. For rank-deficient fits, QR decomposition identifies redundant columns while retaining the intercept and treatment indicator.

## Optional synthetic data generation

### Download ACTG175

Skip this step to reproduce Tables 1–3 with the supplied synthetic data. To retrain the generator, obtain the original [ACTG175 dataset](https://cran.r-project.org/web/packages/speff2trial/refman/speff2trial.html#ACTG175) from the [speff2trial package on CRAN](https://cran.r-project.org/package=speff2trial). The study used version 1.0.5.

Run the following code in R from the repository root. It installs the package if needed, checks the dataset dimensions and treatment counts, and writes a local `ACTG175.csv` next to `generate_synthetic_data.py`. This command replaces any existing CSV of that name. Keep the exported file local and exclude it from Git commits.

```r
if (!requireNamespace("speff2trial", quietly = TRUE)) {
  install.packages("speff2trial", repos = "https://cloud.r-project.org")
}
data("ACTG175", package = "speff2trial")
stopifnot(nrow(ACTG175) == 2139L, ncol(ACTG175) == 27L,
          sum(ACTG175$arms %in% c(0, 1)) == 1054L)
write.csv(ACTG175, "ACTG175.csv", row.names = FALSE)
```

Keep all 2,139 rows in the exported file in their original order.

### Train the generator

[generate_synthetic_data.py](generate_synthetic_data.py) selects the 1,054 participants assigned to zidovudine alone (arm 0) or zidovudine plus didanosine (arm 1). Two Wasserstein generative adversarial networks generate baseline covariates and conditional follow-up CD4 counts. The script uses seed 123 and trains each network for 1,000 epochs on the CPU.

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
