# Example 01: Static Baseline Covariate Threshold Regression (MLE & Bayesian Stan)
#
# Demonstrates:
#   1. Standalone pure-R MLE (`R/threg_markov_mle.R`)
#   2. Fixed-effects Bayesian TR (`stan/threg_static.stan`)
#   3. Random-drift Bayesian TR (`stan/threg_static_re_mu.stan`)
#   4. Correlated bivariate random-effects TR (`stan/threg_static_re_mvn.stan`)
#   5. Survival curve comparison against Kaplan-Meier on `survival::lung`
#
# Run from the repository root:
#   Rscript examples/01_static_baseline.R

library(cmdstanr)
library(posterior)
library(survival)
library(ggplot2)

source("R/threg_markov_mle.R")
source("R/threg_helpers.R")

dir.create("figures", showWarnings = FALSE, recursive = TRUE)

# ---- 1. Prepare NCCTG Lung Cancer dataset (`survival::lung`) ----
df <- survival::lung
df$time_wk <- df$time / 7
df$event <- as.integer(df$status == 2)       # 1 = dead, 0 = right-censored
df$female <- as.integer(df$sex == 2)         # 0 = Male, 1 = Female

cat("=== Dataset summary (survival::lung) ===\n")
cat(sprintf("N = %d, Events = %d (%.1f%%), Female = %d\n\n",
            nrow(df), sum(df$event), 100 * mean(df$event), sum(df$female)))

# ---- 2. Pure-R MLE ----
cat("=== 1) Standalone Pure-R MLE ===\n")
fit_mle <- threg_mle(
  data = df,
  time_col = "time_wk",
  event_col = "event",
  formula_y0 = ~ female,
  formula_mu = ~ female
)
print(fit_mle)

# ---- 3. Bayesian Fixed-Effects Static TR (Stan) ----
cat("\n=== 2) Bayesian Fixed-Effects TR (stan/threg_static.stan) ===\n")
pred_df <- data.frame(female = c(0L, 1L))
t_grid <- seq(1, 150, by = 1)

stan_data_fixed <- prep_threg_static_data(
  data = df,
  time_col = "time_wk",
  event_col = "event",
  formula_y0 = ~ female,
  formula_mu = ~ female,
  pred_data = pred_df,
  t_grid = t_grid,
  prior_sd_y0 = 5.0,
  prior_sd_mu = 5.0
)

mod_fixed <- cmdstan_model("stan/threg_static.stan", quiet = TRUE)
fit_fixed <- mod_fixed$sample(
  data = stan_data_fixed,
  seed = 123,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  refresh = 0
)
print(fit_fixed$summary(variables = c("b_lny0", "b_mu")))

# Compare MLE vs Stan posterior means
stan_means <- fit_fixed$summary(variables = c("b_lny0", "b_mu"))$mean
comp_df <- data.frame(
  parameter = fit_mle$table$parameter,
  mle_est = round(fit_mle$table$estimate, 4),
  mle_se = round(fit_mle$table$se, 4),
  stan_mean = round(stan_means, 4),
  stan_sd = round(fit_fixed$summary(variables = c("b_lny0", "b_mu"))$sd, 4)
)
cat("\nMLE vs Stan (weakly informative N(0, 5) priors):\n")
print(comp_df, row.names = FALSE)

# ---- 4. Bayesian Random-Drift TR (stan/threg_static_re_mu.stan) ----
cat("\n=== 3) Bayesian Random-Drift TR (stan/threg_static_re_mu.stan) ===\n")
stan_data_re_mu <- prep_threg_static_data(
  data = df,
  time_col = "time_wk",
  event_col = "event",
  formula_y0 = ~ female,
  formula_mu = ~ female,
  pred_data = pred_df,
  t_grid = t_grid,
  drop_intercept_mu = TRUE,
  prior_sd_y0 = 2.5,
  prior_sd_mu = 2.5,
  N_mc = 200L
)

mod_re_mu <- cmdstan_model("stan/threg_static_re_mu.stan", quiet = TRUE)
fit_re_mu <- mod_re_mu$sample(
  data = stan_data_re_mu,
  seed = 123,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  adapt_delta = 0.9,
  refresh = 0
)
print(fit_re_mu$summary(variables = c("b_lny0", "a_mu", "a_sig", "b_mu")))

# ---- 5. Bayesian Correlated Bivariate RE TR (stan/threg_static_re_mvn.stan) ----
cat("\n=== 4) Bayesian Correlated Bivariate RE TR (stan/threg_static_re_mvn.stan) ===\n")
stan_data_re_mvn <- prep_threg_static_data(
  data = df,
  time_col = "time_wk",
  event_col = "event",
  formula_y0 = ~ female,
  formula_mu = ~ female,
  pred_data = pred_df,
  t_grid = t_grid,
  drop_intercept_y0 = TRUE,
  drop_intercept_mu = TRUE,
  prior_sd_y0 = 2.5,
  prior_sd_mu = 2.5,
  N_mc = 200L
)

mod_re_mvn <- cmdstan_model("stan/threg_static_re_mvn.stan", quiet = TRUE)
fit_re_mvn <- mod_re_mvn$sample(
  data = stan_data_re_mvn,
  seed = 123,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  adapt_delta = 0.9,
  refresh = 0
)
print(fit_re_mvn$summary(variables = c("chi", "tau", "Omega[1,2]", "b_lny0", "b_mu")))

# ---- 6. Plot Kaplan-Meier vs Bayesian Posterior Survival Curves ----
km_fit <- survfit(Surv(time_wk, event) ~ female, data = df)
km_strata <- rep(c("Male", "Female"), km_fit$strata)
km_df <- data.frame(
  time = km_fit$time,
  surv = km_fit$surv,
  profile = factor(km_strata, levels = c("Male", "Female"))
)
km_df <- rbind(
  data.frame(time = 0, surv = 1, profile = factor(c("Male", "Female"), levels = c("Male", "Female"))),
  km_df
)

surv_fixed <- summarize_survival_draws(fit_fixed, t_grid, labels = c("Male", "Female"))

p <- ggplot() +
  geom_step(data = km_df, aes(x = time, y = surv, color = profile), linewidth = 0.9, alpha = 0.85) +
  geom_ribbon(data = surv_fixed, aes(x = time, ymin = low, ymax = high, fill = profile), alpha = 0.18) +
  geom_line(data = surv_fixed, aes(x = time, y = median, color = profile), linetype = "dashed", linewidth = 0.9) +
  scale_color_manual(values = c("Male" = "#1f77b4", "Female" = "#d62728")) +
  scale_fill_manual(values = c("Male" = "#1f77b4", "Female" = "#d62728")) +
  labs(
    title = "Static Threshold Regression vs. Kaplan-Meier (NCCTG Lung Data)",
    subtitle = "Solid = Kaplan-Meier | Dashed = Stan Posterior Median with 90% Credible Band",
    x = "Time (Weeks)",
    y = "Survival Probability S(t)",
    color = "Group",
    fill = "Group"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top")

ggsave("figures/static_survival_comparison.png", p, width = 8, height = 5, dpi = 150)
cat("\nSaved plot to figures/static_survival_comparison.png\n")
