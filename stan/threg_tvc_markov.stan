// Threshold Regression with Time-Varying Covariates (Markov Decomposition)
// Based on Lee, Whitmore & Rosner (2010), Statistics in Medicine 29(7-8): 896-905.
//
// Longitudinal subject records are decomposed into M start-stop intervals
// (t_{j-1}, t_j] with duration dt = t_j - t_{j-1} > 0 and covariates measured
// at the start of each interval:
//   log(y0_m) = X_y0[m] * b_lny0
//   mu_m      = X_mu[m] * b_mu   (or mu_m = 0 if K_mu == 0, Brownian motion Eq. 19)
//
// Supports two likelihood modes via `interval_censored`:
//   interval_censored = 0 : Exact failure times (Section 7.3, Eq. 12)
//                           event == 1 -> log f(dt | mu, y0, 1)
//                           event == 0 -> log S(dt | mu, y0, 1)
//   interval_censored = 1 : Interval-censored failures (Section 6 & 9, Eq. 18)
//                           event == 1 -> log F(dt | mu, y0, 1)
//                           event == 0 -> log S(dt | mu, y0, 1)

functions {
  real threg_ig_lpdf(real t, real mu, real y0, real sigma2) {
    return log(y0)
           - 0.5 * (log(2 * pi()) + log(sigma2) + 3 * log(t))
           - square(y0 + mu * t) / (2 * sigma2 * t);
  }

  real threg_ig_lcdf(real t, real mu, real y0, real sigma2) {
    real sqrt_s2t = sqrt(sigma2 * t);
    real A = -(y0 + mu * t) / sqrt_s2t;
    real B = (mu * t - y0) / sqrt_s2t;
    return log_sum_exp(
      std_normal_lcdf(A),
      -2 * y0 * mu / sigma2 + std_normal_lcdf(B)
    );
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
  int<lower=1> M;                               // total number of subject-intervals
  int<lower=1> N_subj;                          // number of unique subjects
  array[M] int<lower=1, upper=N_subj> subj_id;  // subject index for each interval
  array[M] real<lower=0> dt;                    // interval duration (tstop - tstart)
  array[M] int<lower=0, upper=1> event;         // 1 = failure in interval, 0 = survived
  int<lower=0, upper=1> interval_censored;      // 0 = exact failure time, 1 = interval-censored

  int<lower=1> K_y0;                            // covariates for log(y0) (incl. intercept)
  matrix[M, K_y0] X_y0;
  int<lower=0> K_mu;                            // covariates for drift mu (0 => mu = 0)
  matrix[M, K_mu] X_mu;

  real<lower=0> prior_sd_y0;
  real<lower=0> prior_sd_mu;
}

parameters {
  vector[K_y0] b_lny0;
  vector[K_mu] b_mu;
}

model {
  vector[M] y0 = exp(X_y0 * b_lny0);
  vector[M] mu = K_mu > 0 ? X_mu * b_mu : rep_vector(0.0, M);

  b_lny0 ~ normal(0, prior_sd_y0);
  if (K_mu > 0) {
    b_mu ~ normal(0, prior_sd_mu);
  }

  for (m in 1:M) {
    if (event[m] == 1) {
      if (interval_censored == 1) {
        target += threg_ig_lcdf(dt[m] | mu[m], y0[m], 1.0);
      } else {
        target += threg_ig_lpdf(dt[m] | mu[m], y0[m], 1.0);
      }
    } else {
      target += threg_ig_lccdf(dt[m] | mu[m], y0[m], 1.0);
    }
  }
}

generated quantities {
  vector[M] log_lik_interval;
  vector[N_subj] log_lik = rep_vector(0.0, N_subj);

  {
    vector[M] y0 = exp(X_y0 * b_lny0);
    vector[M] mu = K_mu > 0 ? X_mu * b_mu : rep_vector(0.0, M);
    for (m in 1:M) {
      if (event[m] == 1) {
        if (interval_censored == 1) {
          log_lik_interval[m] = threg_ig_lcdf(dt[m] | mu[m], y0[m], 1.0);
        } else {
          log_lik_interval[m] = threg_ig_lpdf(dt[m] | mu[m], y0[m], 1.0);
        }
      } else {
        log_lik_interval[m] = threg_ig_lccdf(dt[m] | mu[m], y0[m], 1.0);
      }
      log_lik[subj_id[m]] += log_lik_interval[m];
    }
  }
}
