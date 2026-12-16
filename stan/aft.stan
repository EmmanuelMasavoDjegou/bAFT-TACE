// aft.stan : Bayesian accelerated failure time model for right-censored times (Collett Chapter 16, Equation 16.5).
//   log T_i = mu + offset_i + x_i' beta + sigma * W_i
//   fam = 1 : gamma AFT (Prentice generalized gamma with Q = sigma): T ~ Gamma(shape 1/sigma^2, scale sigma^2 exp(eta))
//   fam = 2 : log-logistic AFT: W standard logistic
//   prior_type = 1 : independent normal(0, sd_beta) on standardized coefficients (vague when sd_beta is large)
//   prior_type = 2 : regularized horseshoe (Piironen and Vehtari 2017) on standardized coefficients
//   prior_type = 3 : multivariate normal prior on (mu, beta, log sigma) (posterior of an earlier cohort used as prior)
data {
  int<lower=1> N; int<lower=0> K; matrix[N, K] X; vector<lower=0>[N] t; array[N] int<lower=0, upper=1> d; vector[N] offset;
  int<lower=1, upper=2> fam; int<lower=1, upper=3> prior_type;
  real sd_beta; real mu_m; real<lower=0> mu_s; real ls_m; real<lower=0> ls_s;
  real<lower=0> hs_tau0; real<lower=0> hs_slab_scale; real<lower=0> hs_slab_df; real<lower=1> hs_nu;
  vector[K + 2] mvn_m; matrix[K + 2, K + 2] mvn_L;     // Cholesky factor of the prior covariance (prior_type 3)
}
transformed data { vector[N] logt = log(t); }
parameters {
  real mu; vector[K] z; real log_sigma;
  vector<lower=0>[prior_type == 2 ? K : 0] lambda; array[prior_type == 2 ? 1 : 0] real<lower=0> tau; array[prior_type == 2 ? 1 : 0] real<lower=0> caux;
}
transformed parameters {
  vector[K] beta; real sigma = exp(log_sigma);
  if (prior_type == 2) { real c = hs_slab_scale * sqrt(caux[1]);
    vector[K] lt = sqrt(c^2 * square(lambda) ./ (c^2 + tau[1]^2 * square(lambda))); beta = z .* lt * tau[1]; }
  else beta = z;
}
model {
  vector[N] eta = mu + offset + (K > 0 ? X * beta : rep_vector(0, N));
  if (prior_type == 3) { vector[K + 2] th; th[1] = mu; if (K > 0) th[2:(K + 1)] = beta; th[K + 2] = log_sigma; th ~ multi_normal_cholesky(mvn_m, mvn_L); }
  else { mu ~ normal(mu_m, mu_s); log_sigma ~ normal(ls_m, ls_s);
    if (prior_type == 1) z ~ normal(0, sd_beta);
    else { z ~ std_normal(); lambda ~ student_t(hs_nu, 0, 1); tau[1] ~ student_t(1, 0, hs_tau0); caux[1] ~ inv_gamma(0.5 * hs_slab_df, 0.5 * hs_slab_df); } }
  if (fam == 1) { real a = 1 / square(sigma);
    for (i in 1:N) { real r = 1 / (square(sigma) * exp(eta[i]));
      if (d[i] == 1) target += gamma_lpdf(t[i] | a, r); else target += gamma_lccdf(t[i] | a, r); } }
  else { vector[N] w = (logt - eta) / sigma;
    for (i in 1:N) { if (d[i] == 1) target += -log_sigma - logt[i] + w[i] - 2 * log1p_exp(w[i]); else target += -log1p_exp(w[i]); } }
}
generated quantities {
  vector[N] log_lik;
  { vector[N] eta = mu + offset + (K > 0 ? X * beta : rep_vector(0, N));
    if (fam == 1) { real a = 1 / square(sigma);
      for (i in 1:N) { real r = 1 / (square(sigma) * exp(eta[i])); log_lik[i] = d[i] == 1 ? gamma_lpdf(t[i] | a, r) : gamma_lccdf(t[i] | a, r); } }
    else { for (i in 1:N) { real w = (logt[i] - eta[i]) / sigma; log_lik[i] = d[i] == 1 ? -log_sigma - logt[i] + w - 2 * log1p_exp(w) : -log1p_exp(w); } } }
}
