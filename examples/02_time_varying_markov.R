# Example 02: Time-Varying Covariates via Markov Threshold Regression
# Based on Lee, Whitmore & Rosner (2010), Statistics in Medicine 29(7-8): 896-905.
#
# Demonstrates:
#   Part A: Real-world start-stop survival data (`survival::heart`, Stanford Heart Transplant)
#           - Standalone pure-R MLE (`R/threg_markov_mle.R`)
#           - Bayesian Markov TR (`stan/threg_tvc_markov.stan`)
#           - Bayesian Markov TR with subject-level random effect (`stan/threg_tvc_markov_re.stan`)
#           - Posterior cumulative survival trajectories for time-varying transplant status
#   Part B: Interval-censored Markov TR parameter recovery (Section 9, Eq. 18-19)
#           - Simulated Brownian motion (mu = 0) & Wiener drift interval-censored cohorts
#           - Verifies both MLE and Stan recover true generating parameters
#
# Run from the repository root:
#   Rscript examples/02_time_varying_markov.R

library(cmdstanr)
library(posterior)
library(survival)
library(ggplot2)

source("R/threg_markov_mle.R")
source("R/threg_helpers.R")

dir.create("figures", showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# PART A: Stanford Heart Transplant Data (`survival::heart`, Exact Failure Times)
# ==============================================================================
cat("==============================================================\n")
cat("PART A: Stanford Heart Transplant Data (Exact Failure Times)\n")
cat("==============================================================\n")

heart_df <- survival::heart
# Scale time to years and age to decades (already centered around 48 yrs in survival::heart)
heart_df$start_yr <- heart_df$start / 365.25
heart_df$stop_yr <- heart_df$stop / 365.25
heart_df$age10 <- heart_df$age / 10
heart_df$transplant <- as.integer(as.character(heart_df$transplant))

cat(sprintf("Subjects = %d, Intervals = %d, Events = %d\n\n",
            length(unique(heart_df$id)), nrow(heart_df), sum(heart_df$event)))

# 1. Pure-R MLE (Exact Failure Time Markov TR, Eq. 12)
cat("--- 1) Pure-R MLE (Markov TR, Exact Failure Times) ---\n")
fit_heart_mle <- threg_mle(
  data = heart_df,
  start_col = "start_yr",
  time_col = "stop_yr",
  event_col = "event",
  formula_y0 = ~ transplant + age10 + surgery,
  formula_mu = ~ transplant + age10,
  interval_censored = FALSE,
  zero_drift = FALSE
)
print(fit_heart_mle)

# 2. Bayesian Markov TR in Stan (stan/threg_tvc_markov.stan)
cat("\n--- 2) Bayesian Markov TR (stan/threg_tvc_markov.stan) ---\n")
stan_heart <- prep_threg_tvc_data(
  data = heart_df,
  id_col = "id",
  start_col = "start_yr",
  stop_col = "stop_yr",
  event_col = "event",
  formula_y0 = ~ transplant + age10 + surgery,
  formula_mu = ~ transplant + age10,
  interval_censored = FALSE,
  zero_drift = FALSE,
  prior_sd_y0 = 5.0,
  prior_sd_mu = 5.0
)

mod_tvc <- cmdstan_model("stan/threg_tvc_markov.stan", quiet = TRUE)
fit_heart_stan <- mod_tvc$sample(
  data = stan_heart,
  seed = 123,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  refresh = 0
)

stan_sum <- fit_heart_stan$summary(variables = c("b_lny0", "b_mu"))
comp_heart <- data.frame(
  parameter = fit_heart_mle$table$parameter,
  mle_est = round(fit_heart_mle$table$estimate, 4),
  mle_se = round(fit_heart_mle$table$se, 4),
  stan_mean = round(stan_sum$mean, 4),
  stan_sd = round(stan_sum$sd, 4),
  rhat = round(stan_sum$rhat, 3)
)
print(comp_heart, row.names = FALSE)

# 3. Bayesian Markov TR with Subject-Level Random Effect (stan/threg_tvc_markov_re.stan)
cat("\n--- 3) Bayesian Markov TR + Subject Random Effect ---\n")
mod_tvc_re <- cmdstan_model("stan/threg_tvc_markov_re.stan", quiet = TRUE)
fit_heart_re <- mod_tvc_re$sample(
  data = stan_heart,
  seed = 123,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  adapt_delta = 0.9,
  refresh = 0
)
print(fit_heart_re$summary(variables = c("b_lny0", "b_mu", "sigma_u")))

# 4. Predict cumulative survival for two 48-year-old patients (age10 = 0, surgery = 0):
#    Profile A: No transplant throughout 3 years -> single interval (0, t]
#    Profile B: Receives heart transplant at t* = 0.25 yrs (3 months) ->
#               Markov transition at t*: S(t) = S_IG(t* | pre) * S_IG(t - t* | post)
t_grid <- seq(0.05, 3.0, by = 0.05)
t_tx <- 0.25

b_y0_draws <- unclass(fit_heart_stan$draws(variables = "b_lny0", format = "draws_matrix"))
b_mu_draws <- unclass(fit_heart_stan$draws(variables = "b_mu", format = "draws_matrix"))
keep <- round(seq(1, nrow(b_y0_draws), length.out = 1000))
b_y0_draws <- b_y0_draws[keep, , drop = FALSE]
b_mu_draws <- b_mu_draws[keep, , drop = FALSE]

x_y0_pre  <- c(1, 0, 0, 0); x_mu_pre  <- c(1, 0, 0)
x_y0_post <- c(1, 1, 0, 0); x_mu_post <- c(1, 1, 0)

surv_no_tx <- matrix(NA_real_, nrow = length(keep), ncol = length(t_grid))
surv_tx_3m <- matrix(NA_real_, nrow = length(keep), ncol = length(t_grid))

for (d in seq_along(keep)) {
  y0_pre  <- exp(sum(x_y0_pre  * b_y0_draws[d, ]))
  mu_pre  <- sum(x_mu_pre  * b_mu_draws[d, ])
  y0_post <- exp(sum(x_y0_post * b_y0_draws[d, ]))
  mu_post <- sum(x_mu_post * b_mu_draws[d, ])

  log_s_pre_grid <- threg_ig_lccdf(t_grid, mu_pre, y0_pre, 1.0)
  surv_no_tx[d, ] <- exp(log_s_pre_grid)

  log_s_at_tx <- threg_ig_lccdf(t_tx, mu_pre, y0_pre, 1.0)
  after <- t_grid > t_tx
  log_s_tx <- log_s_pre_grid
  log_s_tx[after] <- log_s_at_tx + threg_ig_lccdf(t_grid[after] - t_tx, mu_post, y0_post, 1.0)
  surv_tx_3m[d, ] <- exp(log_s_tx)
}

summarize_mat <- function(mat, label) {
  q <- apply(mat, 2, quantile, probs = c(0.05, 0.5, 0.95), na.rm = TRUE)
  data.frame(
    time = c(0, t_grid),
    median = c(1, unname(q[2, ])),
    low = c(1, unname(q[1, ])),
    high = c(1, unname(q[3, ])),
    profile = label
  )
}

s_tvc_plot <- rbind(
  summarize_mat(surv_no_tx, "No Transplant"),
  summarize_mat(surv_tx_3m, "Transplant at 3 Months")
)

p_tvc <- ggplot(s_tvc_plot, aes(x = time, y = median, color = profile, fill = profile)) +
  geom_vline(xintercept = t_tx, linetype = "dotted", color = "gray40") +
  geom_ribbon(aes(ymin = low, ymax = high), alpha = 0.18, color = NA) +
  geom_line(linewidth = 1.0) +
  scale_color_manual(values = c("No Transplant" = "#d62728", "Transplant at 3 Months" = "#2ca02c")) +
  scale_fill_manual(values = c("No Transplant" = "#d62728", "Transplant at 3 Months" = "#2ca02c")) +
  labs(
    title = "Time-Varying Markov Threshold Regression (Stanford Heart Transplant)",
    subtitle = "Posterior median & 90% CrI (age = 48, no prior surgery; dotted = transplant at 0.25 yr)",
    x = "Follow-Up Time (Years)",
    y = "Cumulative Survival Probability S(t)",
    color = "Trajectory",
    fill = "Trajectory"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top")

ggsave("figures/tvc_heart_survival.png", p_tvc, width = 8, height = 5, dpi = 150)
cat("\nSaved plot to figures/tvc_heart_survival.png\n")

# ==============================================================================
# PART B: Interval-Censored Markov TR Parameter Recovery (Lee et al. 2010 Eq. 18-19)
# ==============================================================================
cat("\n==============================================================\n")
cat("PART B: Interval-Censored Markov TR Recovery (Brownian, mu = 0)\n")
cat("==============================================================\n")

true_b_lny0 <- c(0.90, -0.35)
sim_ic <- simulate_markov_tr(
  n_subj = 600,
  n_intervals = 6,
  dt_len = 2.0,
  b_lny0 = true_b_lny0,
  b_mu = NULL,
  interval_censored = TRUE,
  seed = 2026
)
cat(sprintf("Simulated %d subjects, %d intervals, %d events\n\n",
            length(unique(sim_ic$id)), nrow(sim_ic), sum(sim_ic$event)))

# 1. Pure-R MLE (interval_censored = TRUE, zero_drift = TRUE)
fit_ic_mle <- threg_mle(
  data = sim_ic,
  start_col = "tstart",
  time_col = "tstop",
  event_col = "event",
  formula_y0 = ~ x,
  interval_censored = TRUE,
  zero_drift = TRUE
)
print(fit_ic_mle)

# 2. Stan (interval_censored = TRUE, zero_drift = TRUE -> K_mu = 0)
stan_ic <- prep_threg_tvc_data(
  data = sim_ic,
  id_col = "id",
  start_col = "tstart",
  stop_col = "tstop",
  event_col = "event",
  formula_y0 = ~ x,
  interval_censored = TRUE,
  zero_drift = TRUE,
  prior_sd_y0 = 5.0
)

fit_ic_stan <- mod_tvc$sample(
  data = stan_ic,
  seed = 123,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  refresh = 0
)

ic_sum <- fit_ic_stan$summary(variables = "b_lny0")
rec_df <- data.frame(
  parameter = fit_ic_mle$table$parameter,
  truth = true_b_lny0,
  mle_est = round(fit_ic_mle$table$estimate, 4),
  mle_se = round(fit_ic_mle$table$se, 4),
  stan_mean = round(ic_sum$mean, 4),
  stan_sd = round(ic_sum$sd, 4)
)
cat("\nInterval-Censored Parameter Recovery (Truth vs MLE vs Stan):\n")
print(rec_df, row.names = FALSE)
