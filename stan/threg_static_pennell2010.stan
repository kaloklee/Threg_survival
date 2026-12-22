// Bayesian Random-Effects Threshold Regression (Pennell, Whitmore & Lee, 2010)
// Biostatistics (2010), 11(1), 111-126.
//
// Models unobserved between-subject heterogeneity in BOTH initial health and drift:
//   x0_i ~ Normal_+(X_x0[i] * alpha, tau^{-1})   (Eq. 2.6, left-truncated at 0; tau fixed)
//   mu_i = b_i + X_mu[i] * beta                  (Eq. 2.5)
//   b_i  ~ Normal(0, lambda^{-1}),  lambda ~ Gamma(lambda_shape, lambda_rate)
//
// Notes:
//   - Unlike the 2010 Gibbs/rejection sampler, Stan evaluates the exact Inverse Gaussian
//     survival function directly in log-space without requiring data augmentation.
//   - Following Section 2.2 (p. 116), precision `tau` of x0_i is fixed (default tau = 1.0)
//     to avoid weak identifiability; run sensitivity checks with tau = 0.5 and 2.0.
//   - Both X_x0 and X_mu include intercepts (b_i is zero-mean).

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

  // Exact truncated-normal mean E[x0 | loc, tau] for x0 ~ N_+(loc, tau^{-1}) (Eq. 2.7)
  real trunc_normal_pos_mean(real loc, real tau) {
    real sqrt_tau = sqrt(tau);
    real zeta = -sqrt_tau * loc;
    real hazard = exp(std_normal_lpdf(zeta) - std_normal_lccdf(zeta));
    return loc + hazard / sqrt_tau;
  }

  // Inverse-CDF draw from N_+(loc, sd^2)
  real trunc_normal_pos_rng(real loc, real sd) {
    real p0 = std_normal_cdf(-loc / sd);
    real u = uniform_rng(fmin(p0, 1.0 - 1e-12), 1.0 - 1e-15);
    return fmax(1e-8, loc + sd * inv_Phi(u));
  }
}

data {
  int<lower=1> N;
  array[N] real<lower=0> y;                     // observed survival or censoring times
  array[N] int<lower=0, upper=1> event;         // 1 = event, 0 = right-censored

  int<lower=1> K_x0;                            // covariates for x0 location (incl. intercept)
  matrix[N, K_x0] X_x0;
  int<lower=1> K_mu;                            // covariates for drift mu (incl. intercept)
  matrix[N, K_mu] X_mu;

  real<lower=0> tau;                            // fixed precision of x0_i (paper default: 1.0)
  real<lower=0> lambda_shape;                   // Gamma shape for drift RE precision (default: 2.0)
  real<lower=0> lambda_rate;                    // Gamma rate  for drift RE precision (default: 0.5)
  real<lower=0> prior_sd_x0;                    // Normal(0, prior_sd_x0) prior on alpha
  real<lower=0> prior_sd_mu;                    // Normal(0, prior_sd_mu) prior on beta

  // Optional prediction grid
  int<lower=0> N_pred;
  matrix[N_pred, K_x0] X_pred_x0;
  matrix[N_pred, K_mu] X_pred_mu;
  int<lower=0> N_grid;
  array[N_grid] real<lower=0> t_grid;
  int<lower=1> N_mc;                            // Monte Carlo draws for marginal survival
}

transformed data {
  real<lower=0> sd_x0 = inv_sqrt(tau);
}

parameters {
  vector[K_x0] alpha;                           // regression coefficients for x0 location
  vector[K_mu] beta;                            // regression coefficients for drift mu
  real<lower=0> lambda;                         // precision of drift random effect b_i
  vector[N] eta_b;                              // non-centered standard normal draws for b_i
  vector<lower=0, upper=1>[N] u_x0;             // non-centered uniform draws for truncated-normal x0
}

transformed parameters {
  real<lower=0> sd_b = inv_sqrt(lambda);
  vector[N] b = sd_b * eta_b;
  vector[N] mu = b + X_mu * beta;
  vector[N] x0;
  {
    vector[N] loc_x0 = X_x0 * alpha;
    for (i in 1:N) {
      real p0 = std_normal_cdf(-loc_x0[i] / sd_x0);
      real q = p0 + u_x0[i] * (1.0 - p0);
      x0[i] = fmax(1e-8, loc_x0[i] + sd_x0 * inv_Phi(fmin(q, 1.0 - 1e-15)));
    }
  }
}

model {
  alpha ~ normal(0, prior_sd_x0);
  beta ~ normal(0, prior_sd_mu);
  lambda ~ gamma(lambda_shape, lambda_rate);
  eta_b ~ std_normal();
  // u_x0 ~ uniform(0, 1) implicitly via <lower=0, upper=1>

  for (i in 1:N) {
    if (event[i] == 1) {
      target += threg_ig_lpdf(y[i] | mu[i], x0[i], 1.0);
    } else {
      target += threg_ig_lccdf(y[i] | mu[i], x0[i], 1.0);
    }
  }
}

generated quantities {
  vector[N] log_lik;
  matrix[N_pred, N_grid] S_avg;                 // average-subject survival (Eq. 2.7, Pennell Fig. 2)
  matrix[N_pred, N_grid] S_pred;                // population-marginal survival (integrated over x0, b)

  for (i in 1:N) {
    if (event[i] == 1) {
      log_lik[i] = threg_ig_lpdf(y[i] | mu[i], x0[i], 1.0);
    } else {
      log_lik[i] = threg_ig_lccdf(y[i] | mu[i], x0[i], 1.0);
    }
  }

  if (N_pred > 0 && N_grid > 0) {
    vector[N_pred] loc_pred = X_pred_x0 * alpha;
    vector[N_pred] mu_pred = X_pred_mu * beta;
    for (p in 1:N_pred) {
      real x0_avg = trunc_normal_pos_mean(loc_pred[p], tau);
      vector[N_mc] x0_mc;
      vector[N_mc] mu_mc;
      for (m in 1:N_mc) {
        x0_mc[m] = trunc_normal_pos_rng(loc_pred[p], sd_x0);
        mu_mc[m] = mu_pred[p] + normal_rng(0, sd_b);
      }
      for (g in 1:N_grid) {
        S_avg[p, g] = exp(threg_ig_lccdf(t_grid[g] | mu_pred[p], x0_avg, 1.0));
        real s_acc = 0.0;
        for (m in 1:N_mc) {
          s_acc += exp(threg_ig_lccdf(t_grid[g] | mu_mc[m], x0_mc[m], 1.0));
        }
        S_pred[p, g] = s_acc / N_mc;
      }
    }
  }
}
