# Helper Functions for Bayesian Threshold Regression in Stan (cmdstanr)
# Handles data preparation (static & time-varying start-stop) and posterior
# survival curve summarization without requiring any R package build.

#' Prepare Stan data list for static Threshold Regression models
#'
#' Works with:
#'   - `stan/threg_static.stan`        (drop_intercept_y0 = FALSE, drop_intercept_mu = FALSE)
#'   - `stan/threg_static_re_mu.stan`  (drop_intercept_y0 = FALSE, drop_intercept_mu = TRUE)
#'   - `stan/threg_static_re_mvn.stan` (drop_intercept_y0 = TRUE,  drop_intercept_mu = TRUE)
prep_threg_static_data <- function(data,
                                   time_col,
                                   event_col,
                                   formula_y0 = ~ 1,
                                   formula_mu = ~ 1,
                                   pred_data = NULL,
                                   t_grid = NULL,
                                   drop_intercept_y0 = FALSE,
                                   drop_intercept_mu = FALSE,
                                   prior_sd_y0 = 2.5,
                                   prior_sd_mu = 2.5,
                                   N_mc = 200L) {
  y <- as.numeric(data[[time_col]])
  event <- as.integer(data[[event_col]])
  if (any(is.na(y)) || any(y <= 0)) stop("All survival times must be > 0 and non-missing.")
  if (any(!(event %in% c(0L, 1L)))) stop("Event indicator must be 0 or 1.")

  X_y0 <- model.matrix(formula_y0, data = data)
  X_mu <- model.matrix(formula_mu, data = data)

  if (drop_intercept_y0 && "(Intercept)" %in% colnames(X_y0)) {
    X_y0 <- X_y0[, setdiff(colnames(X_y0), "(Intercept)"), drop = FALSE]
  }
  if (drop_intercept_mu && "(Intercept)" %in% colnames(X_mu)) {
    X_mu <- X_mu[, setdiff(colnames(X_mu), "(Intercept)"), drop = FALSE]
  }

  if (!is.null(pred_data) && !is.null(t_grid) && length(t_grid) > 0) {
    X_pred_y0 <- model.matrix(formula_y0, data = pred_data)
    X_pred_mu <- model.matrix(formula_mu, data = pred_data)
    if (drop_intercept_y0 && "(Intercept)" %in% colnames(X_pred_y0)) {
      X_pred_y0 <- X_pred_y0[, setdiff(colnames(X_pred_y0), "(Intercept)"), drop = FALSE]
    }
    if (drop_intercept_mu && "(Intercept)" %in% colnames(X_pred_mu)) {
      X_pred_mu <- X_pred_mu[, setdiff(colnames(X_pred_mu), "(Intercept)"), drop = FALSE]
    }
    N_pred <- nrow(pred_data)
    N_grid <- length(t_grid)
    t_grid_use <- as.numeric(t_grid)
  } else {
    N_pred <- 0L
    N_grid <- 0L
    X_pred_y0 <- matrix(0, nrow = 0, ncol = ncol(X_y0))
    X_pred_mu <- matrix(0, nrow = 0, ncol = ncol(X_mu))
    t_grid_use <- numeric(0)
  }

  out <- list(
    N = length(y),
    y = y,
    event = event,
    K_y0 = ncol(X_y0),
    X_y0 = unname(X_y0),
    K_mu = ncol(X_mu),
    X_mu = unname(X_mu),
    prior_sd_y0 = prior_sd_y0,
    prior_sd_mu = prior_sd_mu,
    N_pred = N_pred,
    X_pred_y0 = unname(X_pred_y0),
    X_pred_mu = unname(X_pred_mu),
    N_grid = N_grid,
    t_grid = t_grid_use,
    N_mc = as.integer(N_mc)
  )
  attr(out, "col_names_y0") <- colnames(X_y0)
  attr(out, "col_names_mu") <- colnames(X_mu)
  out
}

#' Prepare Stan data list for Time-Varying Markov TR models
#'
#' Works with `stan/threg_tvc_markov.stan` and `stan/threg_tvc_markov_re.stan`.
prep_threg_tvc_data <- function(data,
                                id_col,
                                start_col,
                                stop_col,
                                event_col,
                                formula_y0 = ~ 1,
                                formula_mu = ~ 1,
                                interval_censored = FALSE,
                                zero_drift = FALSE,
                                prior_sd_y0 = 2.5,
                                prior_sd_mu = 2.5) {
  dt <- as.numeric(data[[stop_col]] - data[[start_col]])
  event <- as.integer(data[[event_col]])
  if (any(is.na(dt)) || any(dt <= 0)) stop("All interval durations (tstop - tstart) must be > 0.")
  if (any(!(event %in% c(0L, 1L)))) stop("Event indicator must be 0 or 1.")

  subj_factor <- factor(data[[id_col]])
  subj_id <- as.integer(subj_factor)

  X_y0 <- model.matrix(formula_y0, data = data)
  if (zero_drift) {
    X_mu <- matrix(0, nrow = nrow(data), ncol = 0)
    col_names_mu <- character(0)
  } else {
    X_mu <- model.matrix(formula_mu, data = data)
    col_names_mu <- colnames(X_mu)
  }

  out <- list(
    M = nrow(data),
    N_subj = nlevels(subj_factor),
    subj_id = subj_id,
    dt = dt,
    event = event,
    interval_censored = as.integer(isTRUE(interval_censored)),
    K_y0 = ncol(X_y0),
    X_y0 = unname(X_y0),
    K_mu = ncol(X_mu),
    X_mu = unname(X_mu),
    prior_sd_y0 = prior_sd_y0,
    prior_sd_mu = prior_sd_mu
  )
  attr(out, "col_names_y0") <- colnames(X_y0)
  attr(out, "col_names_mu") <- col_names_mu
  out
}

#' Extract and summarize posterior survival curves (`S_pred` or `S_avg`) from a cmdstanr fit
summarize_survival_draws <- function(fit,
                                     t_grid,
                                     labels = NULL,
                                     probs = c(0.05, 0.5, 0.95),
                                     var = "S_pred") {
  draws <- fit$draws(variables = var, format = "draws_matrix")
  cn <- colnames(draws)
  pat <- paste0("^", var, "\\[([0-9]+),([0-9]+)\\]$")
  idx <- regmatches(cn, regexec(pat, cn))
  p_idx <- vapply(idx, function(m) as.integer(m[2]), integer(1))
  g_idx <- vapply(idx, function(m) as.integer(m[3]), integer(1))

  n_pred <- max(p_idx)
  if (is.null(labels)) labels <- paste0("Profile ", seq_len(n_pred))

  q_mat <- apply(draws, 2, quantile, probs = probs, na.rm = TRUE)
  mean_vec <- colMeans(draws, na.rm = TRUE)

  df <- data.frame(
    profile_id = p_idx,
    profile = factor(labels[p_idx], levels = labels),
    time = t_grid[g_idx],
    mean = unname(mean_vec),
    low = unname(q_mat[1, ]),
    median = unname(q_mat[2, ]),
    high = unname(q_mat[3, ]),
    stringsAsFactors = FALSE
  )

  # Prepend t = 0 with S(0) = 1 for every profile
  t0_df <- data.frame(
    profile_id = seq_len(n_pred),
    profile = factor(labels, levels = labels),
    time = 0.0,
    mean = 1.0,
    low = 1.0,
    median = 1.0,
    high = 1.0,
    stringsAsFactors = FALSE
  )

  out <- rbind(t0_df, df)
  out[order(out$profile_id, out$time), ]
}

#' Prepare Stan data list for Pennell, Whitmore & Lee (2010) model
#' Works with `stan/threg_static_pennell2010.stan`.
prep_threg_pennell_data <- function(data,
                                    time_col,
                                    event_col,
                                    formula_x0 = ~ 1,
                                    formula_mu = ~ 1,
                                    pred_data = NULL,
                                    t_grid = NULL,
                                    tau = 1.0,
                                    lambda_shape = 2.0,
                                    lambda_rate = 0.5,
                                    prior_sd_x0 = 10.0,
                                    prior_sd_mu = 5.0,
                                    N_mc = 200L) {
  y <- as.numeric(data[[time_col]])
  event <- as.integer(data[[event_col]])
  if (any(is.na(y)) || any(y <= 0)) stop("All survival times must be > 0 and non-missing.")
  if (any(!(event %in% c(0L, 1L)))) stop("Event indicator must be 0 or 1.")

  X_x0 <- model.matrix(formula_x0, data = data)
  X_mu <- model.matrix(formula_mu, data = data)

  if (!is.null(pred_data) && !is.null(t_grid) && length(t_grid) > 0) {
    X_pred_x0 <- model.matrix(formula_x0, data = pred_data)
    X_pred_mu <- model.matrix(formula_mu, data = pred_data)
    N_pred <- nrow(pred_data)
    N_grid <- length(t_grid)
    t_grid_use <- as.numeric(t_grid)
  } else {
    N_pred <- 0L
    N_grid <- 0L
    X_pred_x0 <- matrix(0, nrow = 0, ncol = ncol(X_x0))
    X_pred_mu <- matrix(0, nrow = 0, ncol = ncol(X_mu))
    t_grid_use <- numeric(0)
  }

  out <- list(
    N = length(y),
    y = y,
    event = event,
    K_x0 = ncol(X_x0),
    X_x0 = unname(X_x0),
    K_mu = ncol(X_mu),
    X_mu = unname(X_mu),
    tau = tau,
    lambda_shape = lambda_shape,
    lambda_rate = lambda_rate,
    prior_sd_x0 = prior_sd_x0,
    prior_sd_mu = prior_sd_mu,
    N_pred = N_pred,
    X_pred_x0 = unname(X_pred_x0),
    X_pred_mu = unname(X_pred_mu),
    N_grid = N_grid,
    t_grid = t_grid_use,
    N_mc = as.integer(N_mc)
  )
  attr(out, "col_names_x0") <- colnames(X_x0)
  attr(out, "col_names_mu") <- colnames(X_mu)
  out
}

#' Predict posterior cumulative survival along a time-varying covariate trajectory
#' Requires `threg_ig_lccdf()` from `R/threg_markov_mle.R`.
predict_tvc_survival_draws <- function(fit,
                                       intervals_df,
                                       formula_y0,
                                       formula_mu = ~ 1,
                                       dt_col = "dt",
                                       zero_drift = FALSE,
                                       probs = c(0.05, 0.5, 0.95),
                                       max_draws = 1000L) {
  dt <- as.numeric(intervals_df[[dt_col]])
  X_y0 <- model.matrix(formula_y0, data = intervals_df)
  b_y0_draws <- unclass(fit$draws(variables = "b_lny0", format = "draws_matrix"))

  n_draws <- nrow(b_y0_draws)
  keep <- if (n_draws > max_draws) round(seq(1, n_draws, length.out = max_draws)) else seq_len(n_draws)
  b_y0_draws <- b_y0_draws[keep, , drop = FALSE]

  if (!zero_drift) {
    X_mu <- model.matrix(formula_mu, data = intervals_df)
    b_mu_draws <- unclass(fit$draws(variables = "b_mu", format = "draws_matrix"))[keep, , drop = FALSE]
  }

  n_steps <- length(dt)
  surv_mat <- matrix(NA_real_, nrow = length(keep), ncol = n_steps)

  for (d in seq_along(keep)) {
    y0_d <- exp(as.vector(X_y0 %*% b_y0_draws[d, ]))
    mu_d <- if (zero_drift) rep(0.0, n_steps) else as.vector(X_mu %*% b_mu_draws[d, ])
    log_s_step <- threg_ig_lccdf(dt, mu_d, y0_d, 1.0)
    surv_mat[d, ] <- exp(cumsum(log_s_step))
  }

  q_mat <- apply(surv_mat, 2, quantile, probs = probs, na.rm = TRUE)
  data.frame(
    time = c(0.0, cumsum(dt)),
    mean = c(1.0, colMeans(surv_mat, na.rm = TRUE)),
    low = c(1.0, unname(q_mat[1, ])),
    median = c(1.0, unname(q_mat[2, ])),
    high = c(1.0, unname(q_mat[3, ]))
  )
}
