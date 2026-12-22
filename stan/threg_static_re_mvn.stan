// Threshold Regression for Survival Analysis (Correlated Bivariate Normal RE)
// Allows correlated individual-level random intercepts on both log(y0) and mu:
//   log(y0_i) = zeta[i, 1] + X_y0[i] * b_lny0
//   mu_i      = zeta[i, 2] + X_mu[i] * b_mu
//   zeta[i]   ~ MultiNormal(chi, Sigma_re)
// Note: Neither X_y0 nor X_mu should include an intercept column (chi holds both intercepts).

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

  int<lower=0> K_y0;                            // non-intercept covariates for log(y0)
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
  int<lower=1> N_mc;                            // Monte Carlo draws to marginalize zeta_i
}

parameters {
  matrix[2, N] eta;                             // non-centered standard normal draws
  cholesky_factor_corr[2] L_Omega;              // Cholesky factor of 2x2 correlation matrix
  row_vector[2] chi;                            // population intercepts: [log(y0), mu]
  vector<lower=0>[2] tau;                       // SDs of random intercepts

  vector[K_y0] b_lny0;
  vector[K_mu] b_mu;
}

transformed parameters {
  matrix[2, 2] L_Sigma = diag_pre_multiply(tau, L_Omega);
  matrix[N, 2] zeta = rep_matrix(chi, N) + (L_Sigma * eta)';
}

model {
  vector[N] lny0 = K_y0 > 0 ? zeta[, 1] + X_y0 * b_lny0 : zeta[, 1];
  vector[N] y0 = exp(lny0);
  vector[N] mu = K_mu > 0 ? zeta[, 2] + X_mu * b_mu : zeta[, 2];

  to_vector(eta) ~ std_normal();
  L_Omega ~ lkj_corr_cholesky(2.0);
  chi[1] ~ normal(0, prior_sd_y0);
  chi[2] ~ normal(0, prior_sd_mu);
  tau ~ normal(0, 1);                           // half-normal(0, 1) prior on RE SDs

  if (K_y0 > 0) {
    b_lny0 ~ normal(0, prior_sd_y0);
  }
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
  matrix[2, 2] Omega = multiply_lower_tri_self_transpose(L_Omega);
  matrix[2, 2] Sigma_re = quad_form_diag(Omega, tau);
  vector[N] log_lik;
  matrix[N_pred, N_grid] S_pred;

  {
    vector[N] y0 = exp(K_y0 > 0 ? zeta[, 1] + X_y0 * b_lny0 : zeta[, 1]);
    vector[N] mu = K_mu > 0 ? zeta[, 2] + X_mu * b_mu : zeta[, 2];
    for (i in 1:N) {
      if (event[i] == 1) {
        log_lik[i] = threg_ig_lpdf(y[i] | mu[i], y0[i], 1.0);
      } else {
        log_lik[i] = threg_ig_lccdf(y[i] | mu[i], y0[i], 1.0);
      }
    }
  }

  if (N_pred > 0 && N_grid > 0) {
    vector[N_pred] lin_y0_pred = K_y0 > 0 ? X_pred_y0 * b_lny0 : rep_vector(0.0, N_pred);
    vector[N_pred] lin_mu_pred = K_mu > 0 ? X_pred_mu * b_mu : rep_vector(0.0, N_pred);
    matrix[N_mc, 2] zeta_draws;
    for (m in 1:N_mc) {
      vector[2] z_std = [std_normal_rng(), std_normal_rng()]';
      zeta_draws[m] = chi + (L_Sigma * z_std)';
    }
    for (p in 1:N_pred) {
      for (g in 1:N_grid) {
        real s_acc = 0.0;
        for (m in 1:N_mc) {
          real y0_m = exp(zeta_draws[m, 1] + lin_y0_pred[p]);
          real mu_m = zeta_draws[m, 2] + lin_mu_pred[p];
          s_acc += exp(threg_ig_lccdf(t_grid[g] | mu_m, y0_m, 1.0));
        }
        S_pred[p, g] = s_acc / N_mc;
      }
    }
  }
}
