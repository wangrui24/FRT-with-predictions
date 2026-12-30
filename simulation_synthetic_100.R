# Repeated complete randomization of the FIRST 100 rows of the supplied data.
# Run five analyses, one for each supplied potential-outcome pair.
# Run with: Rscript simulation_synthetic_100.R

project_dir <- path.expand("~/Documents/Playground/Fisher randomization test/FRT_AIPW")
output_dir <- file.path(project_dir, "simulation_results_2")
if (!dir.exists(output_dir) && !dir.create(output_dir)) {
  stop("Cannot create output directory: ", output_dir)
}
source(file.path(project_dir, "functions.R"))
population <- read.csv(file.path(project_dir, "dat_synthetic_with_prediction.csv"))
stopifnot(nrow(population) >= 100)
population <- population[seq_len(100), ]  # Fix this population for all repetitions.

# 1. Simulation settings ---------------------------------------------------
n_sim <- 1000
n_treated <- 50
n_control <- 50
B <- 4000
alpha <- 0.05
seed <- 1234
n_cores <- 12  # Use 1 for sequential execution; parallel execution uses base R.

analyses <- data.frame(
  analysis = c("original", "rho_25", "rho_50", "rho_75", "rho_100"),
  Y0_column = c("Y0", "Y0_25", "Y0_50", "Y0_75", "Y0_100"),
  Y1_column = c("Y1", "Y1_25", "Y1_50", "Y1_75", "Y1_100"),
  stringsAsFactors = FALSE
)

# Lin's estimator excludes hemo and zprior and uses karnof as a numeric score.
covariates <- c("age", "wtkg", "homo", "drugs", "karnof",
                "z30", "race", "gender", "strat",
                "symptom", "cd40", "cd80")
continuous <- c("age", "wtkg", "karnof", "cd40", "cd80")
required_columns <- unique(c(covariates, analyses$Y0_column, analyses$Y1_column,
                             "Y0_pred", "Y1_pred"))
missing_columns <- setdiff(required_columns, names(population))
if (length(missing_columns) > 0L) {
  stop("Input data is missing columns: ", paste(missing_columns, collapse = ", "))
}
stopifnot(nrow(population) >= n_treated + n_control,
          !anyNA(population[required_columns]))
constant <- covariates[vapply(population[covariates], function(x) {
  length(unique(x)) == 1L
}, logical(1))]
covariates <- setdiff(covariates, constant)
categorical <- setdiff(covariates, continuous)
population[categorical] <- lapply(population[categorical], factor)
cat("Dropped constant covariates:", paste(constant, collapse = ", "), "\n")
analyses$population_ATE <- vapply(seq_len(nrow(analyses)), function(i) {
  mean(population[[analyses$Y1_column[i]]] - population[[analyses$Y0_column[i]]])
}, numeric(1))
cat("Population size:", nrow(population), "\n")
print(analyses, row.names = FALSE)
cat("Testing ATE = 0, without modifying the supplied potential outcomes.\n")

method_names <- c("Unadjusted", "Prediction_CR", "Prediction_GB",
                  "Prediction_min", "Prediction_calibrated_GB",
                  "Prediction_calibrated_min", "Lin_HC0")

# 2. One simulation repetition ---------------------------------------------
one_simulation <- function(s, Y0_column, Y1_column) {
  set.seed(seed + s)
  
  # Randomly reorder the fixed 100 units: first 50 treated, next 50 controls.
  # Every repetition uses the same first 100 rows from the original file.
  rows <- sample.int(nrow(population), n_treated + n_control)
  trial <- population[rows, ]
  trial$Z <- c(rep(1, n_treated), rep(0, n_control))
  trial$Y <- ifelse(trial$Z == 1, trial[[Y1_column]], trial[[Y0_column]])
  trial$zero <- 0
  
  # Reset the seed before each call to use the SAME B treatment permutations.
  # Zero predictions give the studentized, unadjusted difference in means.
  permutation_seed <- seed + n_sim + s
  set.seed(permutation_seed)
  unadjusted <- FRT_AIPW(trial, Y = "Y", Z = "Z",
                         pred_1 = "zero", pred_0 = "zero", B = B)
  
  # Calibrated GB refits each permutation; calibrated min keeps the observed fits.
  set.seed(permutation_seed)
  adjusted <- FRT_AIPW(trial, Y = "Y", Z = "Z",
                       pred_1 = "Y1_pred", pred_0 = "Y0_pred", B = B)
  
  # Lin's fully interacted regression is refitted per permutation, with HC0 SE.
  set.seed(permutation_seed)
  linear <- FRT_linear(trial, Y = "Y", Z = "Z", X = covariates, B = B)
  
  selected <- c("CR", "GB", "min_GB_CR", "calibrated_GB", "calibrated_min")
  results <- rbind(
    unadjusted$results[unadjusted$results$method == "GB", ],
    adjusted$results[match(selected, adjusted$results$method), ],
    linear$results
  )
  results$method <- method_names
  # Record rank deficiency; no assignments or simulations are discarded.
  results$lin_aliased_observed <- linear$aliased_terms[1] > 0
  results$lin_aliased_permutations <- sum(linear$aliased_terms[-1] > 0)
  results$simulation <- s
  results$reject <- results$p_permutation <= alpha
  results <- results[, c("simulation", "method", "estimate", "se", "statistic",
                         "p_normal", "p_permutation", "reject",
                         "lin_aliased_observed", "lin_aliased_permutations")]
  if (s %% 25 == 0) cat("Finished repetition", s, "of", n_sim, "\n")
  results
}

# 3. Repeat the experiment --------------------------------------------------
# Each repetition has its own seed, so results do not depend on worker count.
# Reuse treatment assignments and permutations across all five analyses.
# Y0_pred and Y1_pred remain the same supplied predictions in every analysis.
start_time <- Sys.time()
analysis_outputs <- lapply(seq_len(nrow(analyses)), function(i) {
  current <- analyses[i, ]
  cat("\nAnalysis", i, "of", nrow(analyses), ":", current$analysis,
      "using", current$Y0_column, "and", current$Y1_column,
      "(population ATE =", current$population_ATE, ")\n")
  if (n_cores == 1 || .Platform$OS.type == "windows") {
    simulations <- lapply(seq_len(n_sim), one_simulation,
                          Y0_column = current$Y0_column, Y1_column = current$Y1_column)
  } else {
    simulations <- parallel::mclapply(
      seq_len(n_sim), one_simulation,
      Y0_column = current$Y0_column, Y1_column = current$Y1_column,
      mc.cores = n_cores, mc.set.seed = FALSE
    )
  }
  if (any(vapply(simulations, inherits, logical(1), "try-error"))) {
    stop("A simulation failed in ", current$analysis,
         "; inspect the error before computing rejection rates.")
  }
  results <- do.call(rbind, simulations)
  stopifnot(nrow(results) == n_sim * length(method_names),
            all(is.finite(results$p_permutation)))
  
  # 4. Summarize each outcome pair separately; never pool rejection rates.
  rejection_rates <- do.call(rbind, lapply(method_names, function(m) {
    rejected <- results$reject[results$method == m]
    rate <- mean(rejected)
    # Exact binomial interval remains informative even if all tests reject.
    interval <- binom.test(sum(rejected), length(rejected))$conf.int
    data.frame(method = m, repetitions = length(rejected),
               rejections = sum(rejected), rejection_rate = rate,
               MCSE = sqrt(rate * (1 - rate) / length(rejected)),
               CI_lower = interval[1], CI_upper = interval[2])
  }))
  print(rejection_rates, row.names = FALSE)
  lin_diagnostics <- results[results$method == "Lin_HC0", ]
  cat("Lin observed fits with aliased terms:", sum(lin_diagnostics$lin_aliased_observed),
      "of", n_sim, "\n")
  cat("Lin permutation fits with aliased terms:",
      sum(lin_diagnostics$lin_aliased_permutations), "of", n_sim * B, "\n")
  
  # Tag every output row with its outcome pair and finite-population ATE.
  add_metadata <- function(table) {
    metadata <- current[rep(1L, nrow(table)), , drop = FALSE]
    rownames(metadata) <- NULL
    cbind(metadata, table)
  }
  list(results = add_metadata(results),
       rejection_rates = add_metadata(rejection_rates))
})
results <- do.call(rbind, lapply(analysis_outputs, `[[`, "results"))
rejection_rates <- do.call(rbind, lapply(analysis_outputs, `[[`, "rejection_rates"))
rownames(results) <- rownames(rejection_rates) <- NULL
stopifnot(nrow(results) == nrow(analyses) * n_sim * length(method_names),
          nrow(rejection_rates) == nrow(analyses) * length(method_names))
cat("Elapsed minutes:", as.numeric(difftime(Sys.time(), start_time, units = "mins")), "\n")

write.csv(results, file.path(output_dir, "simulation_synthetic_100_results.csv"), row.names = FALSE)
write.csv(rejection_rates, file.path(output_dir, "simulation_synthetic_100_rejection_rates.csv"), row.names = FALSE)
saveRDS(list(settings = list(n_sim = n_sim, n_treated = n_treated,
                             n_control = n_control, B = B, alpha = alpha,
                             seed = seed, n_cores = n_cores,
                             population_rows = seq_len(100),
                             covariates = covariates,
                             continuous = continuous, categorical = categorical,
                             dropped_constants = constant,
                             analyses = analyses),
             results = results, rejection_rates = rejection_rates,
             session_info = sessionInfo()),
        file.path(output_dir, "simulation_synthetic_100_results.rds"))
