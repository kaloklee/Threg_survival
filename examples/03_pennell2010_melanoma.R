# Example 03: Pennell, Whitmore & Lee (2010) Random-Effects Threshold Regression
# Reproduces the Danish malignant melanoma mortality analysis (Section 4, Biostatistics 11:111-126)
# using `MASS::Melanoma` (205 patients, 57 melanoma deaths, 148 right-censored).
#
# Run from the repository root:
#   Rscript examples/03_pennell2010_melanoma.R

library(cmdstanr)
library(posterior)
library(MASS)
library(ggplot2)

source("R/threg_markov_mle.R")
source("R/threg_helpers.R")

dir.create("figures", showWarnings = FALSE, recursive = TRUE)

# ---- 1. Prepare Danish Melanoma dataset (Section 4.1) ----
data("Melanoma", package = "MASS")
mel <- Melanoma
mel$time_yr <- mel$time / 365.25
mel$event <- as.integer(mel$status == 1)        # 1 = death from melanoma, 0 = alive/other cause
mel$log_thick <- log(mel$thickness)

cat("=== Dataset summary (MASS::Melanoma) ===\n")
cat(sprintf("N = %d, Melanoma deaths = %d, Censored = %d\n\n",
            nrow(mel), sum(mel$event), sum(mel$event == 0)))

# ---- 2. Compare against fixed-effects MLE-NRE (Section 4.3) ----
cat("=== 1) Fixed-Effects MLE-NRE (No Random Effects) ===\n")
fit_mle <- threg_mle(
  data = mel,
  time_col = "time_yr",
  event_col = "event",
  formula_y0 = ~ ulcer + log_thick,
  formula_mu = ~ ulcer + log_thick
)
print(fit_mle)

# ---- 3. Pennell, Whitmore & Lee (2010) Stan Model (tau = 1, lambda ~ Gamma(2, 0.5)) ----
cat("\n=== 2) Pennell, Whitmore & Lee (2010) Bayesian Random-Effects TR ===\n")
# 4 covariate profiles matching Figure 2 (median log_thick = 0.663, 90th pct = 1.91)
pred_df <- data.frame(
  ulcer = c(0L, 1L, 0L, 1L),
  log_thick = c(0.663, 0.663, 1.91, 1.91)
)
t_grid <- seq(0.25, 15.0, by = 0.25)

stan_mel <- prep_threg_pennell_data(
  data = mel,
  time_col = "time_yr",
  event_col = "event",
  formula_x0 = ~ ulcer + log_thick,
  formula_mu = ~ ulcer + log_thick,
  pred_data = pred_df,
  t_grid = t_grid,
  tau = 1.0,
  lambda_shape = 2.0,
  lambda_rate = 0.5,
  prior_sd_x0 = 10.0,
  prior_sd_mu = 5.0,
  N_mc = 200L
)

mod_pennell <- cmdstan_model("stan/threg_static_pennell2010.stan", quiet = TRUE)
fit_pennell <- mod_pennell$sample(
  data = stan_mel,
  seed = 123,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  adapt_delta = 0.95,
  refresh = 0
)

print(fit_pennell$summary(variables = c("alpha", "beta", "lambda", "sd_b")))

# Posterior probabilities Pr(coef < 0 | Data), matching Pennell et al. Figure 1 (p. 119)
draws_mat <- unclass(fit_pennell$draws(variables = c("alpha", "beta"), format = "draws_matrix"))
cat("\nPosterior probabilities Pr(coef < 0 | Data) (cf. Pennell et al. 2010, Fig. 1):\n")
prob_df <- data.frame(
  parameter = c("alpha_0 (Intercept)", "alpha_1 (ulcer)", "alpha_2 (log_thick)",
                "beta_0 (Intercept)",  "beta_1 (ulcer)",  "beta_2 (log_thick)"),
  post_mean = round(colMeans(draws_mat), 3),
  post_sd = round(apply(draws_mat, 2, sd), 3),
  pr_lt_0 = round(colMeans(draws_mat < 0), 3)
)
print(prob_df, row.names = FALSE)

# ---- 4. Plot Average-Subject Survival Curves (matching Pennell et al. Fig. 2) ----
labels <- c(
  "log(thick) = 0.66, ulcer = 0",
  "log(thick) = 0.66, ulcer = 1",
  "log(thick) = 1.91, ulcer = 0",
  "log(thick) = 1.91, ulcer = 1"
)
surv_avg <- summarize_survival_draws(fit_pennell, t_grid, labels = labels, var = "S_avg")
surv_avg$thickness <- ifelse(grepl("0.66", surv_avg$profile), "log(thick) = 0.66 (median)", "log(thick) = 1.91 (90th pct)")
surv_avg$ulcer <- ifelse(grepl("ulcer = 1", surv_avg$profile), "Yes", "No")

p_mel <- ggplot(surv_avg, aes(x = time, y = mean, color = thickness, linetype = ulcer)) +
  geom_line(linewidth = 1.0) +
  scale_color_manual(values = c("log(thick) = 0.66 (median)" = "#1f77b4", "log(thick) = 1.91 (90th pct)" = "#d62728")) +
  scale_linetype_manual(values = c("No" = "solid", "Yes" = "dashed")) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "Pennell, Whitmore & Lee (2010) Random-Effects TR: Melanoma Mortality",
    subtitle = "Posterior mean survival for average subject (Eq. 2.7; tau = 1, lambda ~ Gamma(2, 0.5))",
    x = "Years Post-Surgery",
    y = "Survival Probability S(t)",
    color = "Thickness",
    linetype = "Ulceration"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top")

ggsave("figures/pennell2010_melanoma.png", p_mel, width = 8, height = 5, dpi = 150)
cat("\nSaved plot to figures/pennell2010_melanoma.png\n")
