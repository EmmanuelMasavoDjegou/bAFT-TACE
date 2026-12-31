// aft_ext.stan : extension of aft.stan used only for the sensitivity analyses (scripts 68-71).
//   Same likelihood and parameterization as aft.stan for fam = 1 (gamma) and fam = 2 (log-logistic), plus
//   fam = 3 : Weibull AFT (W standard minimum extreme value)   fam = 4 : log-normal AFT (W standard normal)
//   prior_type 1 normal(0, sd_beta), 2 regularized horseshoe, 3 multivariate normal (posterior of an earlier cohort, covariance
//   possibly inflated to discount it), 4 Student-t(t_df, 0, sd_beta) on the standardized coefficients.
data {
  int<lower=1> N; int<lower=0> K; matrix[N, K] X; vector<lower=0>[N] t; array[N] int<lower=0, upper=1> d; vector[N] offset;
  int<lower=1, upper=4> fam; int<lower=1, upper=4> prior_type;
  real sd_beta; real<lower=0> t_df; real mu_m; real<lower=0> mu_s; real ls_m; real<lower=0> ls_s;
  real<lower=0> hs_tau0; real<lower=0> hs_slab_scale; real<lower=0> hs_slab_df; real<lower=1> hs_nu;
  vector[K + 2] mvn_m; matrix[K + 2, K + 2] mvn_L;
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
    else if (prior_type == 4) z ~ student_t(t_df, 0, sd_beta);
    else { z ~ std_normal(); lambda ~ student_t(hs_nu, 0, 1); tau[1] ~ student_t(1, 0, hs_tau0); caux[1] ~ inv_gamma(0.5 * hs_slab_df, 0.5 * hs_slab_df); } }
  if (fam == 1) { real a = 1 / square(sigma);
    for (i in 1:N) { real r = 1 / (square(sigma) * exp(eta[i]));
      if (d[i] == 1) target += gamma_lpdf(t[i] | a, r); else target += gamma_lccdf(t[i] | a, r); } }
  else { vector[N] w = (logt - eta) / sigma;
    for (i in 1:N) {
      if (fam == 2) { if (d[i] == 1) target += -log_sigma - logt[i] + w[i] - 2 * log1p_exp(w[i]); else target += -log1p_exp(w[i]); }
      else if (fam == 3) { if (d[i] == 1) target += -log_sigma - logt[i] + w[i] - exp(w[i]); else target += -exp(w[i]); }
      else { if (d[i] == 1) target += -log_sigma - logt[i] + std_normal_lpdf(w[i]); else target += std_normal_lccdf(w[i]); } } }
}
generated quantities {
  vector[N] log_lik;
  { vector[N] eta = mu + offset + (K > 0 ? X * beta : rep_vector(0, N));
    for (i in 1:N) {
      if (fam == 1) { real a = 1 / square(sigma); real r = 1 / (square(sigma) * exp(eta[i])); log_lik[i] = d[i] == 1 ? gamma_lpdf(t[i] | a, r) : gamma_lccdf(t[i] | a, r); }
      else { real w = (logt[i] - eta[i]) / sigma;
        if (fam == 2) log_lik[i] = d[i] == 1 ? -log_sigma - logt[i] + w - 2 * log1p_exp(w) : -log1p_exp(w);
        else if (fam == 3) log_lik[i] = d[i] == 1 ? -log_sigma - logt[i] + w - exp(w) : -exp(w);
        else log_lik[i] = d[i] == 1 ? -log_sigma - logt[i] + std_normal_lpdf(w) : std_normal_lccdf(w); } } }
}
