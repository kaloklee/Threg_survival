// Threshold Regression for Survival Analysis (Static Covariates + Random Drift)
// Allows individual-level unobserved heterogeneity (random intercept) on drift mu:
//   log(y0_i) = X_y0[i] * b_lny0
//   mu_i      = a_i + X_mu[i] * b_mu,    a_i ~ Normal(a_mu, a_sig)
// Note: X_mu should NOT include an intercept column (a_mu is the drift intercept).

functions {
  real threg_ig_lpdf(real t, real mu, real y0, real sigma2) {
    return log(y0)
           - 0.5 * (log(2 * pi()) + log(sigma2) + 3 * log(t))
           - square(y0 + mu * t) / (2 * sigma2 * t);
  }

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
  array[N] real<lower=0> y;
  array[N] int<lower=0, upper=1> event;

  int<lower=1> K_y0;                            // covariates for log(y0) (incl. intercept)
  matrix[N, K_y0] X_y0;
  int<lower=0> K_mu;                            // non-intercept covariates for drift mu
  matrix[N, K_mu] X_mu;

  real<lower=0> prior_sd_y0;
  real<lower=0> prior_sd_mu;

  // Optional prediction grid for marginal posterior survival curves
  int<lower=0> N_pred;
  matrix[N_pred, K_y0] X_pred_y0;
  matrix[N_pred, K_mu] X_pred_mu;
  int<lower=0> N_grid;
  array[N_grid] real<lower=0> t_grid;
  int<lower=1> N_mc;                            // Monte Carlo draws to marginalize a_i
}

parameters {
  real a_mu;                                    // population drift intercept
  real<lower=0> a_sig;                          // SD of individual drift random effect
  vector[N] eta;                                // non-centered standard normal draws
  vector[K_y0] b_lny0;
  vector[K_mu] b_mu;
}

transformed parameters {
  vector[N] a = a_mu + a_sig * eta;
}

model {
  vector[N] y0 = exp(X_y0 * b_lny0);
  vector[N] mu = K_mu > 0 ? a + X_mu * b_mu : a;

  a_mu ~ normal(0, prior_sd_mu);
  a_sig ~ normal(0, 1);                         // half-normal(0, 1) prior on RE SD
  eta ~ std_normal();
  b_lny0 ~ normal(0, prior_sd_y0);
  if (K_mu > 0) {
    b_mu ~ normal(0, prior_sd_mu);
  }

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
    vector[N] mu = K_mu > 0 ? a + X_mu * b_mu : a;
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
    vector[N_pred] lin_mu_pred = K_mu > 0 ? X_pred_mu * b_mu : rep_vector(0.0, N_pred);
    vector[N_mc] a_draws;
    for (m in 1:N_mc) {
      a_draws[m] = normal_rng(a_mu, a_sig);
    }
    for (p in 1:N_pred) {
      for (g in 1:N_grid) {
        real s_acc = 0.0;
        for (m in 1:N_mc) {
          s_acc += exp(threg_ig_lccdf(t_grid[g] | a_draws[m] + lin_mu_pred[p], y0_pred[p], 1.0));
        }
        S_pred[p, g] = s_acc / N_mc;
      }
    }
  }
}
