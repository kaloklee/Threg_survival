# Standalone Pure-R Maximum Likelihood Estimation for Threshold Regression
# Supports:
#   1. Static baseline covariates (Lee & Whitmore 2006; Xiao et al. 2015)
#   2. Time-varying covariates via Markov decomposition (Lee, Whitmore & Rosner 2010)
#      - Exact failure times (Section 7.3, Eq. 12)
#      - Interval-censored failures (Section 6 & 9, Eq. 18)
#      - Optional zero-drift Brownian motion model (mu = 0, Eq. 19)
#
# Dependencies: base R + stats only (no Stan or external packages required).

# ---- Numerically stable log-space helpers ----

.log_sum_exp <- function(a, b) {
  m <- pmax(a, b)
  m + log(exp(a - m) + exp(b - m))
}

.log_diff_exp <- function(u, v) {
  # Computes log(exp(u) - exp(v)) safely for u > v; returns -Inf if v >= u
  out <- rep(-Inf, length(u))
  ok <- is.finite(u) & (u > v)
  if (any(ok)) {
    diff_vu <- v[ok] - u[ok]
    out[ok] <- u[ok] + log1p(-exp(diff_vu))
  }
  out
}

# ---- First-hitting-time Inverse Gaussian distribution (sigma^2 = 1 default) ----

threg_ig_lpdf <- function(t, mu, y0, sigma2 = 1.0) {
  log(y0) - 0.5 * (log(2 * pi) + log(sigma2) + 3 * log(t)) -
    (y0 + mu * t)^2 / (2 * sigma2 * t)
}

threg_ig_lcdf <- function(t, mu, y0, sigma2 = 1.0) {
  sqrt_s2t <- sqrt(sigma2 * t)
  A <- -(y0 + mu * t) / sqrt_s2t
  B <- (mu * t - y0) / sqrt_s2t
  term1 <- pnorm(A, lower.tail = TRUE, log.p = TRUE)
  term2 <- -2 * y0 * mu / sigma2 + pnorm(B, lower.tail = TRUE, log.p = TRUE)
  .log_sum_exp(term1, term2)
}

threg_ig_lccdf <- function(t, mu, y0, sigma2 = 1.0) {
  sqrt_s2t <- sqrt(sigma2 * t)
  A <- -(y0 + mu * t) / sqrt_s2t
  B <- (mu * t - y0) / sqrt_s2t
  u <- pnorm(A, lower.tail = FALSE, log.p = TRUE)
  v <- -2 * y0 * mu / sigma2 + pnorm(B, lower.tail = TRUE, log.p = TRUE)
  .log_diff_exp(u, v)
}

# ---- Maximum Likelihood Estimator ----

#' Fit Threshold Regression (Static or Time-Varying Markov TR) via MLE
#'
#' @param data Data frame (one row per subject for static TR, or one row per
#'   start-stop interval for time-varying Markov TR).
#' @param time_col Name of the event/censoring time column (or interval stop time
#'   when `start_col` is provided).
#' @param event_col Name of the binary event indicator column (1 = event, 0 = censored/survived).
#' @param formula_y0 Right-hand-side formula for log initial health status `log(y0)`.
#' @param formula_mu Right-hand-side formula for drift `mu` (ignored if `zero_drift = TRUE`).
#' @param start_col Optional name of interval start-time column for start-stop
#'   longitudinal data (`dt = data[[time_col]] - data[[start_col]]`).
#' @param interval_censored Logical; if `TRUE`, events use `log F(dt)` (Eq. 18);
#'   if `FALSE`, events use exact failure density `log f(dt)` (Eq. 12).
#' @param zero_drift Logical; if `TRUE`, fixes `mu = 0` (Brownian motion FHT, Eq. 19).
#' @param init Optional numeric vector of starting parameter values.
#' @param method Optimization method passed to `stats::optim()` (default `"BFGS"`).
#' @param control List of control parameters for `stats::optim()`.
#' @return An object of class `"threg_mle"`.
threg_mle <- function(data,
                      time_col,
                      event_col,
                      formula_y0 = ~ 1,
                      formula_mu = ~ 1,
                      start_col = NULL,
                      interval_censored = FALSE,
                      zero_drift = FALSE,
                      init = NULL,
                      method = "BFGS",
                      control = list(maxit = 2000, reltol = 1e-12)) {
  if (!is.null(start_col)) {
    dt <- as.numeric(data[[time_col]] - data[[start_col]])
  } else {
    dt <- as.numeric(data[[time_col]])
  }
  event <- as.integer(data[[event_col]])

  if (any(is.na(dt)) || any(dt <= 0)) {
    stop("All time durations (dt) must be strictly positive and non-missing.")
  }
  if (any(!(event %in% c(0L, 1L)))) {
    stop("Event indicator must contain only 0 and 1.")
  }

  X_y0 <- model.matrix(formula_y0, data = data)
  K_y0 <- ncol(X_y0)

  if (zero_drift) {
    X_mu <- matrix(0, nrow = nrow(data), ncol = 0)
    K_mu <- 0L
  } else {
    X_mu <- model.matrix(formula_mu, data = data)
    K_mu <- ncol(X_mu)
  }

  ev1 <- event == 1L
  ev0 <- !ev1

  neg_log_lik <- function(theta) {
    b_y0 <- theta[seq_len(K_y0)]
    lny0 <- as.vector(X_y0 %*% b_y0)
    # Guard against numerical overflow in exp(lny0) during line search
    if (any(lny0 > 50) || any(lny0 < -50)) {
      return(1e12)
    }
    y0 <- exp(lny0)
    mu <- if (K_mu > 0L) as.vector(X_mu %*% theta[K_y0 + seq_len(K_mu)]) else rep(0.0, length(dt))

    ll <- numeric(length(dt))
    if (any(ev1)) {
      ll[ev1] <- if (interval_censored) {
        threg_ig_lcdf(dt[ev1], mu[ev1], y0[ev1], 1.0)
      } else {
        threg_ig_lpdf(dt[ev1], mu[ev1], y0[ev1], 1.0)
      }
    }
    if (any(ev0)) {
      ll[ev0] <- threg_ig_lccdf(dt[ev0], mu[ev0], y0[ev0], 1.0)
    }
    val <- -sum(ll)
    if (!is.finite(val)) 1e12 else val
  }

  if (is.null(init)) {
    init_y0 <- rep(0, K_y0)
    init_y0[1] <- log(sqrt(median(dt)))
    init_mu <- if (K_mu > 0L) rep(0, K_mu) else numeric(0)
    if (K_mu > 0L) init_mu[1] <- -0.1
    init <- c(init_y0, init_mu)
  }

  opt <- optim(
    par = init,
    fn = neg_log_lik,
    method = method,
    hessian = TRUE,
    control = control
  )

  # Fallback to Nelder-Mead -> BFGS refinement if initial BFGS did not converge
  if (opt$convergence != 0) {
    opt_nm <- optim(par = opt$par, fn = neg_log_lik, method = "Nelder-Mead",
                    control = list(maxit = 5000))
    opt <- optim(par = opt_nm$par, fn = neg_log_lik, method = method,
                 hessian = TRUE, control = control)
  }

  par_names <- c(
    paste0("lny0:", colnames(X_y0)),
    if (K_mu > 0L) paste0("mu:", colnames(X_mu)) else character(0)
  )
  names(opt$par) <- par_names

  vcov_mat <- tryCatch(
    solve(opt$hessian),
    error = function(e) matrix(NA_real_, nrow = length(opt$par), ncol = length(opt$par))
  )
  rownames(vcov_mat) <- colnames(vcov_mat) <- par_names
  se <- suppressWarnings(sqrt(diag(vcov_mat)))
  z_val <- opt$par / se
  p_val <- 2 * pnorm(-abs(z_val))

  coef_table <- data.frame(
    parameter = par_names,
    component = c(rep("log(y0)", K_y0), rep("mu", K_mu)),
    term = c(colnames(X_y0), if (K_mu > 0L) colnames(X_mu) else character(0)),
    estimate = unname(opt$par),
    se = unname(se),
    z = unname(z_val),
    p_value = unname(p_val),
    ci_low = unname(opt$par - qnorm(0.975) * se),
    ci_high = unname(opt$par + qnorm(0.975) * se),
    stringsAsFactors = FALSE
  )

  n_par <- length(opt$par)
  log_lik <- -opt$value
  n_obs <- length(dt)

  structure(
    list(
      coefficients = opt$par,
      b_lny0 = setNames(opt$par[seq_len(K_y0)], colnames(X_y0)),
      b_mu = if (K_mu > 0L) setNames(opt$par[K_y0 + seq_len(K_mu)], colnames(X_mu)) else numeric(0),
      table = coef_table,
      vcov = vcov_mat,
      logLik = log_lik,
      AIC = -2 * log_lik + 2 * n_par,
      BIC = -2 * log_lik + log(n_obs) * n_par,
      n_obs = n_obs,
      n_events = sum(ev1),
      convergence = opt$convergence,
      interval_censored = interval_censored,
      zero_drift = zero_drift,
      formula_y0 = formula_y0,
      formula_mu = formula_mu
    ),
    class = "threg_mle"
  )
}

print.threg_mle <- function(x, digits = 4, ...) {
  mode_str <- if (x$interval_censored) "Interval-Censored" else "Exact Failure Time"
  drift_str <- if (x$zero_drift) "Zero Drift (mu = 0, Brownian Motion)" else "Wiener Drift (mu = X_mu * b_mu)"
  cat("Threshold Regression MLE\n")
  cat("  Likelihood :", mode_str, "\n")
  cat("  Process    :", drift_str, "\n")
  cat(sprintf("  Records    : %d (%d events)\n", x$n_obs, x$n_events))
  cat(sprintf("  LogLik     : %.4f  |  AIC: %.2f  |  BIC: %.2f\n", x$logLik, x$AIC, x$BIC))
  cat(sprintf("  Converged  : %s (code %d)\n\n", x$convergence == 0, x$convergence))

  tbl <- x$table[, c("component", "term", "estimate", "se", "z", "p_value")]
  tbl$estimate <- round(tbl$estimate, digits)
  tbl$se <- round(tbl$se, digits)
  tbl$z <- round(tbl$z, 2)
  tbl$p_value <- signif(tbl$p_value, 3)
  print(tbl, row.names = FALSE)
  invisible(x)
}

#' Predict static survival curves from a fitted `threg_mle` object
predict_survival_mle <- function(fit, newdata, t_grid) {
  X_y0 <- model.matrix(fit$formula_y0, data = newdata)
  y0 <- exp(as.vector(X_y0 %*% fit$b_lny0))
  mu <- if (fit$zero_drift) {
    rep(0.0, nrow(newdata))
  } else {
    X_mu <- model.matrix(fit$formula_mu, data = newdata)
    as.vector(X_mu %*% fit$b_mu)
  }

  out_list <- lapply(seq_len(nrow(newdata)), function(p) {
    surv_vals <- ifelse(
      t_grid <= 0,
      1.0,
      exp(threg_ig_lccdf(t_grid, mu[p], y0[p], 1.0))
    )
    data.frame(profile = p, time = t_grid, surv = surv_vals)
  })
  do.call(rbind, out_list)
}

#' Predict cumulative survival along a piecewise-constant time-varying covariate path
#' using Markov decomposition: S(t_k) = prod_{j=1}^k S_IG(dt_j | mu_{j-1}, y_{j-1})
predict_tvc_survival_mle <- function(fit, intervals_df, dt_col = "dt") {
  dt <- as.numeric(intervals_df[[dt_col]])
  X_y0 <- model.matrix(fit$formula_y0, data = intervals_df)
  y0 <- exp(as.vector(X_y0 %*% fit$b_lny0))
  mu <- if (fit$zero_drift) {
    rep(0.0, nrow(intervals_df))
  } else {
    X_mu <- model.matrix(fit$formula_mu, data = intervals_df)
    as.vector(X_mu %*% fit$b_mu)
  }

  log_s_step <- threg_ig_lccdf(dt, mu, y0, 1.0)
  cum_time <- c(0, cumsum(dt))
  cum_surv <- c(1.0, exp(cumsum(log_s_step)))
  data.frame(time = cum_time, surv = cum_surv)
}

#' Simulate longitudinal Markov TR data (exact or interval-censored) for testing
#'
#' Draws exact Inverse Gaussian first-hitting times within each Markov interval
#' using the Michael-Schucany-Haas (1976) algorithm (or Levy/folded-normal when mu = 0).
simulate_markov_tr <- function(n_subj = 400,
                               n_intervals = 5,
                               dt_len = 1.0,
                               b_lny0 = c(0.8, -0.4),
                               b_mu = NULL,
                               interval_censored = FALSE,
                               seed = 42) {
  set.seed(seed)

  rfht_wiener <- function(n, y0, mu) {
    # Sample first-hitting time of 0 for Wiener process starting at y0 > 0 with drift mu, sigma^2 = 1
    out <- rep(Inf, n)
    for (i in seq_len(n)) {
      if (abs(mu[i]) < 1e-12) {
        # Brownian motion: S = y0^2 / Z^2 where Z ~ N(0, 1)
        z <- rnorm(1)
        out[i] <- y0[i]^2 / (z^2)
      } else {
        # For mu > 0, process hits 0 with probability exp(-2 * y0 * mu)
        if (mu[i] > 0 && runif(1) > exp(-2 * y0[i] * mu[i])) {
          out[i] <- Inf
        } else {
          # Conditional on hitting 0, S ~ IG(mean = y0 / |mu|, shape = y0^2)
          mean_ig <- y0[i] / abs(mu[i])
          lam_ig <- y0[i]^2
          v <- rnorm(1)^2
          x <- mean_ig + (mean_ig^2 * v) / (2 * lam_ig) -
            (mean_ig / (2 * lam_ig)) * sqrt(4 * mean_ig * lam_ig * v + mean_ig^2 * v^2)
          if (runif(1) <= mean_ig / (mean_ig + x)) {
            out[i] <- x
          } else {
            out[i] <- mean_ig^2 / x
          }
        }
      }
    }
    out
  }

  rows <- vector("list", n_subj * n_intervals)
  idx <- 0L
  for (i in seq_len(n_subj)) {
    x_val <- rnorm(1, 0, 1)
    t_cur <- 0.0
    for (j in seq_len(n_intervals)) {
      # Time-varying covariate evolves across intervals
      if (j > 1) x_val <- 0.7 * x_val + rnorm(1, 0.15, 0.5)
      y0_ij <- exp(b_lny0[1] + b_lny0[2] * x_val)
      mu_ij <- if (is.null(b_mu)) 0.0 else (b_mu[1] + b_mu[2] * x_val)
      dt_ij <- if (length(dt_len) == 1L) dt_len else dt_len[j]

      s_draw <- rfht_wiener(1L, y0_ij, mu_ij)
      failed <- s_draw <= dt_ij
      idx <- idx + 1L
      if (failed) {
        t_end <- if (interval_censored) (t_cur + dt_ij) else (t_cur + s_draw)
        rows[[idx]] <- data.frame(
          id = i, interval = j, tstart = t_cur, tstop = t_end,
          event = 1L, x = x_val
        )
        break
      } else {
        rows[[idx]] <- data.frame(
          id = i, interval = j, tstart = t_cur, tstop = t_cur + dt_ij,
          event = 0L, x = x_val
        )
        t_cur <- t_cur + dt_ij
      }
    }
  }
  do.call(rbind, rows[seq_len(idx)])
}
