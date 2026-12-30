# Run from the FRT_AIPW project directory.
# local() ensures the 10 workers are stopped on completion or error.
local({
  source("functions.R", local = TRUE)
  library(ranger)
  library(foreach)
  library(doSNOW)
  
  # 1. Simulation settings ---------------------------------------------------
  n_cores <- 10
  sample_sizes <- c(100, 300, 500)
  external_N <- 1000
  n_sim <- 1000
  n_permutations <- 4000
  tau_values <- c(0, 0.1, 0.2)
  alpha <- 0.05
  
  # Forest settings follow the earlier simulation report; no tuning on trial Y.
  num_trees <- 200
  mtry <- 2
  min_node_size <- 5
  outcome_formula <- Y ~ X1 + X2 + X3 + X4 + X5 + B1 + B2
  prediction_methods <- c("none", "external_lm", "external_rf")
  output_dir <- "simulation_results_1"
  dir.create(output_dir, showWarnings = FALSE)
  
  # Socket workers run separate R sessions on macOS. Each forest uses one thread.
  cluster <- parallel::makePSOCKcluster(n_cores)
  on.exit({
    parallel::stopCluster(cluster)
    foreach::registerDoSEQ()
  }, add = TRUE)
  doSNOW::registerDoSNOW(cluster)
  
  simulation_results <- vector("list", length(sample_sizes) * length(tau_values))
  scenario_index <- 0
  total_simulations <- length(sample_sizes) * length(tau_values) * n_sim
  
  for (N in sample_sizes) {
    # 2. Generate ONE trial and ONE external population for this N ------------
    # Generate at ATE = 0; obtain the alternative later by shifting Y1.
    set.seed(10000 + N)
    trial_population <- data_gen_1(N = N, tau_bar = 0)
    external_population <- data_gen_1(N = external_N, tau_bar = 0, external = TRUE)
    
    # Store the fixed populations so the conditional simulation is inspectable.
    saveRDS(list(trial = trial_population, external = external_population),
            file.path(output_dir, paste0("populations_N", N, ".rds")))
    
    # Reuse these trial assignments across scenarios and prediction strategies.
    set.seed(20000 + N)
    trial_assignments <- replicate(n_sim, sample(rep(c(0, 1), each = N / 2)))
    saveRDS(trial_assignments,
            file.path(output_dir, paste0("assignments_N", N, ".rds")))
    
    for (tau_bar in tau_values) {
      trial <- trial_population
      trial$Y1 <- trial_population$Y1 + tau_bar
      trial$tau <- trial$Y1 - trial$Y0
      external <- external_population
      external$Y1 <- external_population$Y1 + tau_bar
      external$tau <- external$Y1 - external$Y0
      external$Y <- with(external, Z * Y1 + (1 - Z) * Y0)
      
      # 3. Fit external prediction models ONCE for this fixed scenario --------
      # The same external units and treatment labels are used for all ATEs.
      for (arm in 0:1) {
        training_data <- external[external$Z == arm, ]
        external_lm <- lm(outcome_formula, data = training_data)
        external_rf <- ranger(
          outcome_formula, data = training_data,
          num.trees = num_trees, mtry = mtry, min.node.size = min_node_size,
          num.threads = 1, seed = 30000 + N + arm
        )
        trial[[paste0("external_lm_", arm)]] <- predict(external_lm, newdata = trial)
        trial[[paste0("external_rf_", arm)]] <- predict(
          external_rf, data = trial, num.threads = 1
        )$predictions
      }
      
      # Zero predictions give the unadjusted difference in means.
      trial$none_1 <- 0
      trial$none_0 <- 0

      # The main process reports each completed repetition, in completion order.
      report_progress <- function(completed, simulation_id) {
        completed_total <- scenario_index * n_sim + completed
        message(sprintf(
          "Overall: %d/%d (%.2f%%) | N = %d, ATE = %.2f | Completed: %d/%d (replicate %d)",
          completed_total, total_simulations,
          100 * completed_total / total_simulations,
          N, tau_bar, completed, n_sim, simulation_id
        ))
      }
      
      # One parallel task tests all three strategies for one assignment.
      # Explicit seeds below preserve the serial results regardless of scheduling.
      results <- foreach(
        simulation = seq_len(n_sim), .packages = "ranger", .inorder = TRUE,
        .options.snow = list(progress = report_progress, preschedule = FALSE)
      ) %dopar% {
        repetition_results <- vector("list", length(prediction_methods))
        result_index <- 0
        # 4. Randomize the fixed trial population and reveal observed outcomes -
        trial$Z <- trial_assignments[, simulation]
        trial$Y <- with(trial, Z * Y1 + (1 - Z) * Y0)
        
        # 5. Plug predictions into FRT_AIPW ----------------------------------
        # FRT_AIPW computes estimates, SEs, and normal/permutation p-values.
        # Resetting the seed gives every prediction strategy the same permutations.
        for (prediction_method in prediction_methods) {
          set.seed(3000000 + 1000 * N + simulation)
          test <- FRT_AIPW(
            dataset = trial, Y = "Y", Z = "Z",
            pred_1 = paste0(prediction_method, "_1"),
            pred_0 = paste0(prediction_method, "_0"), B = n_permutations
          )
          
          # 6. Store one row per test; retain calibration fallback diagnostics --
          result_index <- result_index + 1
          repetition_results[[result_index]] <- data.frame(
            N = N, tau_bar = tau_bar, simulation = simulation,
            prediction = prediction_method, test$results,
            reject_normal = test$results$p_normal <= alpha,
            reject_permutation = test$results$p_permutation <= alpha,
            calibration_fallback_observed = test$calibration_fallback[1],
            calibration_fallback_fraction = mean(test$calibration_fallback[-1])
          )
        }
        do.call(rbind, repetition_results)
      }
      
      scenario_index <- scenario_index + 1
      simulation_results[[scenario_index]] <- do.call(rbind, results)
      write.csv(simulation_results[[scenario_index]],
                file.path(output_dir, paste0("results_N", N, "_ATE", tau_bar, ".csv")),
                row.names = FALSE)
    }
  }
  
  # 7. Summarize conditional type I error and power ---------------------------
  simulation_results <- do.call(rbind, simulation_results)
  rownames(simulation_results) <- NULL
  rejection_rates <- aggregate(
    cbind(reject_normal, reject_permutation) ~ N + tau_bar + prediction + method,
    data = simulation_results, FUN = mean
  )
  rejection_rates$mcse_normal <- with(rejection_rates,
                                      sqrt(reject_normal * (1 - reject_normal) / n_sim)
  )
  rejection_rates$mcse_permutation <- with(rejection_rates,
                                           sqrt(reject_permutation * (1 - reject_permutation) / n_sim)
  )
  write.csv(simulation_results, file.path(output_dir, "simulation_results.csv"),
            row.names = FALSE)
  write.csv(rejection_rates, file.path(output_dir, "rejection_rates.csv"),
            row.names = FALSE)
  saveRDS(list(dgp = "data_gen_1", n_cores = n_cores,
               sample_sizes = sample_sizes, external_N = external_N,
               n_sim = n_sim, n_permutations = n_permutations,
               tau_values = tau_values, alpha = alpha,
               num_trees = num_trees, mtry = mtry, min_node_size = min_node_size,
               session_info = sessionInfo()),
          file.path(output_dir, "settings.rds"))
  print(rejection_rates)
})
