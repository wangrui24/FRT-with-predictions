

data_gen <- function(N = 300, tau_bar = 0) {
  # Equal allocation requires an even population size.
  if (N < 4 || N %% 2 != 0) {
    stop("N must be an even integer of at least 4.")
  }

  # Baseline covariates and threshold indicators.
  X1 <- rnorm(N)
  X2 <- rnorm(N)
  X3 <- rnorm(N)
  X4 <- rnorm(N)
  X5 <- rnorm(N)
  B1 <- rbinom(N, 1, 0.5)
  B2 <- rbinom(N, 1, 0.5)

  I1 <- as.numeric(X1 > 0)
  I2 <- as.numeric(X2 > 0)
  I3 <- as.numeric(X3 > 0.5)
  I4 <- as.numeric(X4 < -0.5)

  # Control potential outcome, with standard Gaussian noise.
  epsilon <- rnorm(N)
  Y0 <- 1 + 0.6 * X1 - 0.4 * X2 + 0.3 * X5 +
    0.8 * I1 - 0.6 * I2 + 0.5 * I3 +
    0.7 * I1 * I2 - 0.5 * I3 * I4 + 0.4 * B1 * I2 + epsilon

  # Center heterogeneity so the finite-population ATE equals tau_bar.
  h <- 0.5 * I1 - 0.4 * I2 + 0.6 * I1 * I3 - 0.5 * B2 * I4
  tau <- tau_bar + h - mean(h)
  Y1 <- Y0 + tau

  # Complete randomization: exactly N / 2 units receive treatment.
  Z <- sample(rep(c(0, 1), each = N / 2))
  Y <- Z * Y1 + (1 - Z) * Y0

  # Y0, Y1, and tau are simulation truth, not predictors for fitting models.
  data.frame(X1, X2, X3, X4, X5, B1, B2, Z, Y, Y0, Y1, tau)
}


# Strong threshold heterogeneity with shared, low-variance outcome noise.
data_gen_1 <- function(N = 300, tau_bar = 0, external = FALSE) {
  if (!external && (N < 4 || N %% 2 != 0)) {
    stop("Trial N must be an even integer of at least 4.")
  }

  # External covariates differ from those in the randomized trial.
  if (external) {
    X1 <- runif(N, -2, 2)
    X2 <- runif(N, -2, 2)
    X3 <- runif(N, -2, 2)
    X4 <- runif(N, -2, 2)
    X5 <- runif(N, -2, 2)
    B1 <- rbinom(N, 1, 0.3)
    B2 <- rbinom(N, 1, 0.3)
  } else {
    X1 <- rnorm(N)
    X2 <- rnorm(N)
    X3 <- rnorm(N)
    X4 <- rnorm(N)
    X5 <- rnorm(N)
    B1 <- rbinom(N, 1, 0.5)
    B2 <- rbinom(N, 1, 0.5)
  }

  # Center within this population so the finite-population ATE is tau_bar.
  h <- 1.5 * as.numeric(X1 > 0) + 1.5 * as.numeric(X2 > 0)
  h_centered <- h - mean(h)
  tau <- tau_bar + h_centered

  # The SAME noise enters both outcomes and cancels from the treatment effect.
  mu <- 1 + 0.5 * X3
  epsilon <- rnorm(N, sd = 0.5)
  Y0 <- mu - h_centered / 2 + epsilon
  Y1 <- mu + h_centered / 2 + tau_bar + epsilon

  # External treatment is observational; the trial uses complete randomization.
  if (external) {
    propensity <- plogis(0.1 + X1 - X2 + B1)
    Z <- rbinom(N, 1, propensity)
  } else {
    propensity <- rep(0.5, N)
    Z <- sample(rep(c(0, 1), each = N / 2))
  }
  Y <- Z * Y1 + (1 - Z) * Y0

  # Potential outcomes and tau are simulation truth, not fitting covariates.
  data.frame(X1, X2, X3, X4, X5, B1, B2, Z, Y, Y0, Y1, tau, propensity)
}



# Strong threshold heterogeneity with shared, low-variance outcome noise.
data_gen_2 <- function(N = 300, tau_bar = 0, external = FALSE) {
  if (!external && (N < 4 || N %% 2 != 0)) {
    stop("Trial N must be an even integer of at least 4.")
  }
  
  # External covariates differ from those in the randomized trial.
  if (external) {
    X1 <- runif(N, -2, 2)
    X2 <- runif(N, -2, 2)
    X3 <- runif(N, -2, 2)
    X4 <- runif(N, -2, 2)
    X5 <- runif(N, -2, 2)
    B1 <- rbinom(N, 1, 0.3)
    B2 <- rbinom(N, 1, 0.3)
  } else {
    X1 <- rnorm(N)
    X2 <- rnorm(N)
    X3 <- rnorm(N)
    X4 <- rnorm(N)
    X5 <- rnorm(N)
    B1 <- rbinom(N, 1, 0.5)
    B2 <- rbinom(N, 1, 0.5)
  }
  
  # Center within this population so the finite-population ATE is tau_bar.
  h <- 1.5 * as.numeric(X1 > 0) + 1.5 * as.numeric(X2 > 0)
  h_centered <- h - mean(h)
  tau <- tau_bar + h_centered
  
  # The SAME noise enters both outcomes and cancels from the treatment effect.
  mu <- 1 + 0.5 * X3
  epsilon <- rnorm(N, sd = 0.5)
  Y0 <- mu - h_centered / 2 + epsilon
  Y1 <- mu + h_centered / 2 + tau_bar + epsilon
  
  # External data contain only controls; the trial uses complete randomization.
  if (external) {
    propensity <- rep(0, N)
    Z <- rep(0, N)
  } else {
    propensity <- rep(0.5, N)
    Z <- sample(rep(c(0, 1), each = N / 2))
  }
  Y <- Z * Y1 + (1 - Z) * Y0
  
  # Potential outcomes and tau are simulation truth, not fitting covariates.
  data.frame(X1, X2, X3, X4, X5, B1, B2, Z, Y, Y0, Y1, tau, propensity)
}



# Y, Z, pred_1, and pred_0 are column names supplied as strings.
# Set the random seed before calling this function for reproducibility.
FRT_AIPW <- function(dataset, Y, Z, pred_1, pred_0, B = 1999) {
  y <- dataset[[Y]]
  z <- dataset[[Z]]
  m1 <- dataset[[pred_1]]
  m0 <- dataset[[pred_0]]

  N <- nrow(dataset)
  N1 <- sum(z == 1)
  N0 <- sum(z == 0)

  p1 <- N1 / N
  p0 <- N0 / N

  # Keep predictions fixed; GB selects residuals by the current assignment
  # as in Section 3.2 and its proof.
  e1 <- y - m1
  e0 <- y - m0
  g <- p0 * m1 + p1 * m0
  r <- y - g

  # Keep an intercept and the independent prediction columns.
  # This retains one score when m1 and m0 differ only by a constant.
  calibration_X <- cbind(intercept = 1, m1, m0)
  calibration_qr <- qr(calibration_X, tol = 1e-7)
  calibration_X <- calibration_X[
    , calibration_qr$pivot[seq_len(calibration_qr$rank)], drop = FALSE
  ]

  # Row 1 is the observed assignment; the remaining B rows are permutations.
  estimates <- standard_errors <- statistics <- matrix(
    NA_real_, nrow = B + 1, ncol = 7,
    dimnames = list(NULL, c("GB", "CR", "EIF", "min_GB_CR",
                            "calibrated_GB", "calibrated_CR", "calibrated_min"))
  )
  calibration_fallback <- logical(B + 1)

  for (b in seq_len(B + 1)) {
    if (b == 1) {
      w <- z
    } else {
      w <- sample(z)
    }
    treated <- w == 1
    control <- w == 0

    # AIPW estimate and the two residual-based standard errors.
    tau_hat <- mean(m1 - m0) +
      mean(y[treated] - m1[treated]) - mean(y[control] - m0[control])
    se_GB <- sqrt(var(e1[treated]) / N1 + var(e0[control]) / N0)
    se_CR <- sqrt(var(r[treated]) / N1 + var(r[control]) / N0)

    # Recompute the EIF and minimum standard errors for the current assignment.
    phi <- (m1 - m0 - tau_hat) +
      w / p1 * e1 - (1 - w) / p0 * e0
    se_EIF <- sqrt(var(phi) / N)
    se_min <- min(se_GB, se_CR)

    # Refit arm-specific OLS on the retained frozen prediction columns.
    fit1 <- lm.fit(calibration_X[treated, , drop = FALSE], y[treated])
    fit0 <- lm.fit(calibration_X[control, , drop = FALSE], y[control])
    calibration_fallback[b] <- ncol(calibration_X) == 1 ||
      fit1$rank < ncol(calibration_X) || fit0$rank < ncol(calibration_X)

    if (calibration_fallback[b]) {
      # Use the unadjusted statistic if no score varies or an arm is singular.
      tau_cal <- mean(y[treated]) - mean(y[control])
      se_cal <- sqrt(var(y[treated]) / N1 + var(y[control]) / N0)
      se_cal_CR <- se_cal
    } else {
      f1 <- drop(calibration_X %*% fit1$coefficients)
      f0 <- drop(calibration_X %*% fit0$coefficients)

      # OLS intercepts make within-arm residual means zero.
      tau_cal <- mean(f1 - f0)
      # Use residual sample variances, not regression residual mean squares.
      se_cal <- sqrt(var(fit1$residuals) / N1 + var(fit0$residuals) / N0)

      # CR residuals use the calibrated predictions for the current assignment.
      g_cal <- p0 * f1 + p1 * f0
      r_cal <- y - g_cal
      se_cal_CR <- sqrt(var(r_cal[treated]) / N1 + var(r_cal[control]) / N0)
    }

    # Section 4.3: freeze the observed calibration for cal,min.
    if (b == 1) {
      if (calibration_fallback[b]) {
        e1_fixed <- e0_fixed <- r_fixed <- y
      } else {
        e1_fixed <- y - f1
        e0_fixed <- y - f0
        r_fixed <- r_cal
      }
    }

    # Reuse the observed statistic for exact ties in the permutation test.
    if (identical(w, z)) {
      tau_cal_min <- tau_cal
      se_cal_min <- min(se_cal, se_cal_CR)
    } else {
      tau_cal_min <- mean(r_fixed[treated]) - mean(r_fixed[control])
      se_fixed_GB <- sqrt(var(e1_fixed[treated]) / N1 + var(e0_fixed[control]) / N0)
      se_fixed_CR <- sqrt(var(r_fixed[treated]) / N1 + var(r_fixed[control]) / N0)
      se_cal_min <- min(se_fixed_GB, se_fixed_CR)
    }

    estimates[b, ] <- c(tau_hat, tau_hat, tau_hat, tau_hat, tau_cal, tau_cal,
                        tau_cal_min)
    standard_errors[b, ] <- c(se_GB, se_CR, se_EIF, se_min, se_cal, se_cal_CR,
                              se_cal_min)
    statistics[b, ] <- estimates[b, ] / standard_errors[b, ]
  }

  # Two-sided tests of ATE = 0, including the Monte Carlo +1 correction.
  p_permutation <- numeric(ncol(statistics))
  for (j in seq_len(ncol(statistics))) {
    p_permutation[j] <- (1 + sum(abs(statistics[-1, j]) >=
      abs(statistics[1, j]))) / (B + 1)
  }

  results <- data.frame(
    method = colnames(statistics),
    estimate = unname(estimates[1, ]),
    se = unname(standard_errors[1, ]),
    statistic = unname(statistics[1, ]),
    p_normal = unname(2 * pnorm(-abs(statistics[1, ]))),
    p_permutation = p_permutation
  )

  list(
    results = results,
    permutation_statistics = statistics[-1, , drop = FALSE],
    calibration_fallback = calibration_fallback
  )
}


# Y and Z are column names; X is a character vector of covariate names.
# Encode categorical covariates as factors before calling this function.
# Lin's fully interacted estimator with the HC0 (Eicker-Huber-White) SE,
# as in Zhao and Ding (2021), Section 2.2. Assumes complete randomization.
# Set the random seed before calling this function for reproducibility.
FRT_linear <- function(dataset, Y, Z, X, B = 1999) {

  y <- dataset[[Y]]
  z <- dataset[[Z]]
  N <- nrow(dataset)
  # Expand factors into dummy variables before centering.
  x <- if (length(X)) {
    model.matrix(~ ., data = dataset[X])[, -1, drop = FALSE]
  } else {
    matrix(numeric(0), N, 0)
  }
  if (any(!is.finite(x))) {
    stop("Covariates must be finite and have no missing values.")
  }
  # Center once at the full-sample means, which do not depend on assignment.
  if (ncol(x)) x <- sweep(x, 2, colMeans(x), "-")

  # Row 1 is the observed assignment; the remaining B rows are permutations.
  estimates <- standard_errors <- statistics <- matrix(
    NA_real_, nrow = B + 1, ncol = 1,
    dimnames = list(NULL, "Lin")
  )
  aliased_terms <- integer(B + 1)

  for (b in seq_len(B + 1)) {
    if (b == 1) {
      w <- z
    } else {
      w <- sample(z)
    }

    # Refit Y on (1, w, centered X, w * centered X) for every assignment.
    design <- cbind(intercept = 1, treatment = w, x, w * x)
    fit <- lm.fit(design, y)
    # A rare factor level may be absent from one arm. As in lm(), omit
    # aliased columns using the QR pivot, retaining the treatment coefficient.
    aliased_terms[b] <- ncol(design) - fit$rank
    if (aliased_terms[b] > 0) {
      keep <- sort(fit$qr$pivot[seq_len(fit$rank)])
      if (!all(c(1L, 2L) %in% keep)) {
        stop("The intercept or treatment coefficient is not retained by the regression.")
      }
      design <- design[, keep, drop = FALSE]
      fit <- lm.fit(design, y)
    }
    if (fit$df.residual <= 0) {
      stop(sprintf("Lin regression has no residual degrees of freedom at assignment %d.", b))
    }
    tau_hat <- unname(fit$coefficients[2])

    # HC0: (D'D)^(-1) D' diag(residuals^2) D (D'D)^(-1).
    # Obtain the treatment diagonal via QR, accounting for column pivoting.
    bread <- chol2inv(qr.R(fit$qr))
    unpivot <- order(fit$qr$pivot)
    bread <- bread[unpivot, unpivot, drop = FALSE]
    treatment_weights <- drop(design %*% bread[, 2])
    se <- sqrt(sum((treatment_weights * fit$residuals)^2))
    if (!is.finite(se) || se <= 0) {
      stop(sprintf("Lin robust standard error is zero or non-finite at assignment %d.", b))
    }

    estimates[b, 1] <- tau_hat
    standard_errors[b, 1] <- se
    statistics[b, 1] <- tau_hat / se
  }

  # Two-sided tests of ATE = 0, including the Monte Carlo +1 correction.
  p_permutation <- (1 + sum(abs(statistics[-1, 1]) >=
    abs(statistics[1, 1]))) / (B + 1)

  results <- data.frame(
    method = colnames(statistics),
    estimate = unname(estimates[1, ]),
    se = unname(standard_errors[1, ]),
    statistic = unname(statistics[1, ]),
    p_normal = unname(2 * pnorm(-abs(statistics[1, ]))),
    p_permutation = p_permutation
  )

  list(
    results = results,
    permutation_statistics = statistics[-1, , drop = FALSE],
    aliased_terms = aliased_terms
  )
}
