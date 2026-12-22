// Threshold Regression for Survival Analysis (Static Baseline Covariates)
// First-hitting-time Inverse Gaussian model (Lee & Whitmore 2006; Xiao et al. 2015)
//
// Latent health process Y(t) is a Wiener diffusion starting at y0 > 0 with
// drift mu and unit variance (sigma^2 = 1 for identifiability):
//   log(y0_i) = X_y0[i] * b_lny0
//   mu_i      = X_mu[i] * b_mu

functions {
  // Log-density of the first-hitting-time Inverse Gaussian distribution
  real threg_ig_lpdf(real t, real mu, real y0, real sigma2) {
    return log(y0)
           - 0.5 * (log(2 * pi()) + log(sigma2) + 3 * log(t))
           - square(y0 + mu * t) / (2 * sigma2 * t);
  }

  // Log-CDF: log P(S <= t)
  real threg_ig_lcdf(real t, real mu, real y0, real sigma2) {
    real sqrt_s2t = sqrt(sigma2 * t);
    real A = -(y0 + mu * t) / sqrt_s2t;
    real B = (mu * t - y0) / sqrt_s2t;
    return log_sum_exp(
      std_normal_lcdf(A),
      -2 * y0 * mu / sigma2 + std_normal_lcdf(B)
    );
  }

  // Log-survival (CCDF): log P(S > t)
  real threg_ig_lccdf(real t, real mu, real y0, real sigma2) {
    real sqrt_s2t = sqrt(sigma2 * t);
    real A = -(y0 + mu * t) / sqrt_s2t;
    real B = (mu * t - y0) / sqrt_s2t;
    real u = std_normal_lccdf(A);
    real v = -2 * y0 * mu / sigma2 + std_normal_lcdf(B);
    if (v >= u) {
      return negative_infinity();
    }
    return log_diff_exp(u, v);
  }
}

data {
  int<lower=1> N;
  array[N] real<lower=0> y;                     // observed survival or censoring times
  array[N] int<lower=0, upper=1> event;         // 1 = event, 0 = right-censored

  int<lower=1> K_y0;                            // covariates for log(y0) (incl. intercept)
  matrix[N, K_y0] X_y0;
  int<lower=1> K_mu;                            // covariates for drift mu (incl. intercept)
  matrix[N, K_mu] X_mu;

  real<lower=0> prior_sd_y0;                    // Normal(0, prior_sd_y0) prior on b_lny0
  real<lower=0> prior_sd_mu;                    // Normal(0, prior_sd_mu) prior on b_mu

  // Optional prediction grid for posterior survival curves
  int<lower=0> N_pred;
  matrix[N_pred, K_y0] X_pred_y0;
  matrix[N_pred, K_mu] X_pred_mu;
  int<lower=0> N_grid;
  array[N_grid] real<lower=0> t_grid;
}

parameters {
  vector[K_y0] b_lny0;                          // regression coefficients for log(y0)
  vector[K_mu] b_mu;                            // regression coefficients for drift mu
}

model {
  vector[N] y0 = exp(X_y0 * b_lny0);
  vector[N] mu = X_mu * b_mu;

  b_lny0 ~ normal(0, prior_sd_y0);
  b_mu ~ normal(0, prior_sd_mu);

  for (i in 1:N) {
    if (event[i] == 1) {
      target += threg_ig_lpdf(y[i] | mu[i], y0[i], 1.0);
    } else {
      target += threg_ig_lccdf(y[i] | mu[i], y0[i], 1.0);
    }
  }
}

generated quantities {
  vector[N] log_lik;
  matrix[N_pred, N_grid] S_pred;

  {
    vector[N] y0 = exp(X_y0 * b_lny0);
    vector[N] mu = X_mu * b_mu;
    for (i in 1:N) {
      if (event[i] == 1) {
        log_lik[i] = threg_ig_lpdf(y[i] | mu[i], y0[i], 1.0);
      } else {
        log_lik[i] = threg_ig_lccdf(y[i] | mu[i], y0[i], 1.0);
      }
    }
  }

  if (N_pred > 0 && N_grid > 0) {
    vector[N_pred] y0_pred = exp(X_pred_y0 * b_lny0);
    vector[N_pred] mu_pred = X_pred_mu * b_mu;
    for (p in 1:N_pred) {
      for (g in 1:N_grid) {
        S_pred[p, g] = exp(threg_ig_lccdf(t_grid[g] | mu_pred[p], y0_pred[p], 1.0));
      }
    }
  }
}
