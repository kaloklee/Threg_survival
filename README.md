# Threg_survival

Bayesian (**Stan**) and standalone pure-**R MLE** implementations of **Threshold Regression (TR)** for survival analysis — covering both **static baseline covariates** (with optional random effects) and **time-varying covariates** via Markov decomposition.

Threshold Regression models time-to-event data as the **first-hitting time (FHT)** of an absorbing boundary (zero) by a latent Wiener diffusion health process $\{Y(t), t \ge 0\}$. Because covariates can affect both the initial health status $\ln(y_0)$ and the drift rate $\mu$, Threshold Regression naturally accommodates **non-proportional hazards** (including crossing survival curves) while offering direct mechanistic interpretation.

No R package build is required — every `.stan` model is self-contained, and the MLE solver uses only base R + `stats`.

---

## Repository Structure

```text
Threg_survival/
├── stan/
│   ├── threg_static.stan             # Static baseline covariates (fixed effects)
│   ├── threg_static_re_mu.stan       # Static + individual random intercept on drift (mu)
│   ├── threg_static_pennell2010.stan # Pennell, Whitmore & Lee (2010): random drift + N_+ initial state
│   ├── threg_tvc_markov.stan         # Time-varying covariates (Markov TR: exact or interval-censored)
│   └── threg_tvc_markov_re.stan      # Time-varying Markov TR + subject-level frailty on ln(y0)
├── R/
│   ├── threg_helpers.R               # Data preparation & posterior survival curve helpers for cmdstanr
│   └── threg_markov_mle.R            # Standalone pure-R MLE for static & time-varying Markov TR
├── examples/
│   ├── 01_static_baseline.R          # Static TR (MLE + Stan + RE models) on survival::lung
│   ├── 02_time_varying_markov.R      # Time-varying Markov TR on survival::heart + interval-censored check
│   └── 03_pennell2010_melanoma.R     # Reproduces Pennell et al. (2010) Section 4 on MASS::Melanoma
└── figures/
    ├── static_survival_comparison.png
    ├── tvc_heart_survival.png
    └── pennell2010_melanoma.png
```

---

## Model Overview

### 1. Static Baseline Threshold Regression (Lee & Whitmore, 2006)
A subject starts at latent health level $y_0 > 0$ and evolves according to a Wiener process with drift $\mu$ and variance $\sigma^2 = 1$ (fixed for identifiability):

$$\ln(y_{0,i}) = X_{y_0,i}\beta_{y_0}, \qquad \mu_i = X_{\mu,i}\beta_\mu$$

The first-hitting time $S = \inf\{t > 0 : Y(t) \le 0\}$ has log-density and survival function:

$$\log f(t \mid \mu, y_0, 1) = \log y_0 - \tfrac{1}{2}\big(\log(2\pi) + 3\log t\big) - \frac{(y_0 + \mu t)^2}{2t}$$

$$S(t \mid \mu, y_0, 1) = 1 - \Phi\!\left(-\frac{y_0 + \mu t}{\sqrt{t}}\right) - \exp(-2 y_0 \mu)\,\Phi\!\left(\frac{\mu t - y_0}{\sqrt{t}}\right)$$

All Stan and R implementations compute $\log F(t)$ and $\log S(t)$ directly in log-space (`log_sum_exp` / `log_diff_exp` with `std_normal_lcdf` / `std_normal_lccdf`) to avoid overflow/underflow when $\mu < 0$ or $S(t)$ is small.

- **`stan/threg_static.stan`**: Fixed effects with separate design matrices `X_y0` and `X_mu` (matching `threg` formula syntax `~ x1 | x2`), arbitrary event ordering via an `event` indicator, `log_lik` for LOO-CV, and a general prediction grid `S_pred`.
- **`stan/threg_static_re_mu.stan`**: Adds a non-centered individual random intercept $a_i \sim \mathcal{N}(a_\mu, a_\sigma)$ on drift $\mu_i$, with Monte Carlo marginal survival curves.
- **`stan/threg_static_pennell2010.stan`**: Implements **Pennell, Whitmore & Lee (2010)** directly — normal random intercept on drift ($\mu_i = b_i + X_{\mu,i}\beta$, $b_i \sim \mathcal{N}(0, \lambda^{-1})$) and left-truncated normal random initial state ($x_{0i} \sim \mathcal{N}_+(X_{x_0,i}\alpha, \tau^{-1})$ with fixed precision $\tau$), using a non-centered inverse-CDF parameterization for clean HMC mixing. Computes both average-subject survival `S_avg` (Eq. 2.7) and population-marginal survival `S_pred`.

### 2. Time-Varying Covariates via Markov Decomposition (Lee, Whitmore & Rosner, 2010)
Longitudinal survival records are split into start-stop intervals $(t_{j-1}, t_j]$ of duration $\Delta t_{ij} = t_{ij} - t_{i,j-1} > 0$ with covariates $z_{i,j-1}$ measured at the start of each interval:

- **Exact failure times** (`interval_censored = 0`, Section 7.3, Eq. 12): survived intervals contribute $\log S(\Delta t_{ij} \mid \mu_{i,j-1}, y_{i,j-1})$; failing intervals contribute $\log f(\Delta t_{ij} \mid \mu_{i,j-1}, y_{i,j-1})$.
- **Interval-censored failures** (`interval_censored = 1`, Section 6 & 9, Eq. 18): survived intervals contribute $\log S(\Delta t_{ij} \mid \mu_{i,j-1}, y_{i,j-1})$; failing intervals contribute $\log F(\Delta t_{ij} \mid \mu_{i,j-1}, y_{i,j-1})$.
- **Zero-drift Brownian motion mode** (`K_mu = 0` in Stan / `zero_drift = TRUE` in R MLE, Section 9, Eq. 19): sets $\mu = 0$, useful when short uniform follow-up intervals make $\ln(y_0)$ and $\mu$ weakly separable.
- **Subject-level random effects** (`stan/threg_tvc_markov_re.stan`): adds a subject-level random intercept $u_i \sim \mathcal{N}(0, \sigma_u)$ on $\ln(y_{i,j-1})$ across repeated intervals of the same subject, and aggregates `log_lik` at the subject level for leave-one-subject-out cross-validation.

---

## Quick Start

### Requirements
- **Pure-R MLE**: Base R (`stats`) only.
- **Bayesian Stan**: `cmdstanr`, `posterior`, `survival`, `ggplot2` (and a working CmdStan installation).

### Run the Examples
From the repository root:

```bash
Rscript examples/01_static_baseline.R
Rscript examples/02_time_varying_markov.R
Rscript examples/03_pennell2010_melanoma.R
```

### Example: Standalone Pure-R MLE for Time-Varying Markov TR

```r
source("R/threg_markov_mle.R")

heart_df <- survival::heart
heart_df$start_yr <- heart_df$start / 365.25
heart_df$stop_yr  <- heart_df$stop / 365.25
heart_df$age10    <- heart_df$age / 10
heart_df$transplant <- as.integer(as.character(heart_df$transplant))

fit_mle <- threg_mle(
  data              = heart_df,
  start_col         = "start_yr",
  time_col          = "stop_yr",
  event_col         = "event",
  formula_y0        = ~ transplant + age10 + surgery,
  formula_mu        = ~ transplant + age10,
  interval_censored = FALSE,
  zero_drift        = FALSE
)
print(fit_mle)
```

### Example: Bayesian Time-Varying Markov TR in Stan

```r
library(cmdstanr)
source("R/threg_helpers.R")

stan_data <- prep_threg_tvc_data(
  data              = heart_df,
  id_col            = "id",
  start_col         = "start_yr",
  stop_col          = "stop_yr",
  event_col         = "event",
  formula_y0        = ~ transplant + age10 + surgery,
  formula_mu        = ~ transplant + age10,
  interval_censored = FALSE,
  zero_drift        = FALSE
)

mod <- cmdstan_model("stan/threg_tvc_markov.stan")
fit <- mod$sample(data = stan_data, seed = 123, chains = 4, parallel_chains = 4)
fit$summary(variables = c("b_lny0", "b_mu"))
```

---

## Example Outputs

### Static Baseline TR vs. Kaplan-Meier (`survival::lung`)
![Static Threshold Regression vs Kaplan-Meier](figures/static_survival_comparison.png)

### Time-Varying Markov TR (`survival::heart`)
![Time-Varying Markov Threshold Regression](figures/tvc_heart_survival.png)

### Pennell, Whitmore & Lee (2010) Random-Effects TR (`MASS::Melanoma`)
![Pennell 2010 Melanoma Survival Curves](figures/pennell2010_melanoma.png)

---

## References

- Lee, M.-L. T., & Whitmore, G. A. (2006). Threshold regression for survival analysis: Modeling event times by a stochastic process reaching a boundary. *Statistical Science*, 21(4), 501–513.
- Lee, M.-L. T., Whitmore, G. A., & Rosner, B. A. (2010). Threshold regression for survival data with time-varying covariates. *Statistics in Medicine*, 29(7–8), 896–905.
- Pennell, M. L., Whitmore, G. A., & Lee, M.-L. T. (2010). Bayesian random-effects threshold regression with application to survival data with nonproportional hazards. *Biostatistics*, 11(1), 111–126.
- Xiao, T., Whitmore, G. A., He, X., & Lee, M.-L. T. (2015). The R package `threg` to implement threshold regression models. *Journal of Statistical Software*, 66(8), 1–16.

Contact: kaloklee@gmail.com
