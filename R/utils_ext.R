# utils_ext.R : helpers for the sensitivity analyses (scripts 68-71). Sources utils_bayes.R unchanged and adds
#   fit_ext()   : the same Bayesian AFT fit as fit_bayes(), with the extended Stan model (Weibull and log-normal families,
#                 Student-t prior, inflated multivariate normal prior) and full MCMC diagnostics
#   mcmc_diag() : R-hat (rank-normalized), bulk and tail ESS, MCSE, divergences, tree-depth saturation and E-BFMI
#   surv_ext()  : posterior survival draws for any of the four families
source("R/utils_bayes.R"); suppressMessages(library(posterior))
STAN_EXT <- readRDS("stan/aft_ext_compiled.rds")
FAMCODE <- c(gamma = 1L, loglogistic = 2L, weibull = 3L, lognormal = 4L)

mcmc_diag <- function(f, pars = c("mu", "beta", "log_sigma"), max_td = 12) {
  a <- as_draws_array(as.array(f, pars = pars)); s <- summarise_draws(a, "rhat", "ess_bulk", "ess_tail", "mcse_mean",
    mcse_q2.5 = function(x) mcse_quantile(x, probs = 0.025), mcse_q97.5 = function(x) mcse_quantile(x, probs = 0.975), "sd")
  sp <- get_sampler_params(f, inc_warmup = FALSE)
  ebfmi <- sapply(sp, function(x) { e <- x[, "energy__"]; sum(diff(e)^2) / sum((e - mean(e))^2) })
  list(table = as.data.frame(s), rhat_max = max(s$rhat), ess_bulk_min = min(s$ess_bulk), ess_tail_min = min(s$ess_tail),
       mcse_ratio_max = max(s$mcse_mean / s$sd), divergences = sum(sapply(sp, function(x) sum(x[, "divergent__"]))),
       treedepth_hits = sum(sapply(sp, function(x) sum(x[, "treedepth__"] >= max_td))), ebfmi_min = min(ebfmi),
       n_draws = sum(sapply(sp, nrow)), chains = length(sp)) }

fit_ext <- function(time, status, X, fam = "gamma", prior = c("normal", "horseshoe", "mvn", "student"), ctr = NULL, scl = NULL,
                    offset = NULL, mu_prior = c(0, 10), ls_prior = c(0, 10), sd_beta = 10, t_df = 3, hs_p0 = 3, hs_slab_scale = 2,
                    hs_slab_df = 4, mvn = NULL, mcmc = MCMC, keep_fit = FALSE, loo = TRUE, init_at_prior = FALSE) {
  prior <- match.arg(prior); K <- ncol(X); N <- length(time)
  if (K > 0) { if (is.null(ctr)) ctr <- colMeans(X); if (is.null(scl)) scl <- apply(X, 2, sd); Z <- sweep(sweep(X, 2, ctr), 2, scl, "/") } else Z <- matrix(0, N, 0)
  if (is.null(offset)) offset <- rep(0, N)
  sd <- list(N = N, K = K, X = Z, t = time, d = as.integer(status), offset = offset, fam = FAMCODE[[fam]],
    prior_type = switch(prior, normal = 1L, horseshoe = 2L, mvn = 3L, student = 4L), sd_beta = sd_beta, t_df = t_df,
    mu_m = mu_prior[1], mu_s = mu_prior[2], ls_m = ls_prior[1], ls_s = ls_prior[2],
    hs_tau0 = if (K > hs_p0) hs_p0 / (K - hs_p0) / sqrt(N) else 1, hs_slab_scale = hs_slab_scale, hs_slab_df = hs_slab_df, hs_nu = 1,
    mvn_m = if (prior == "mvn") mvn$m else rep(0, K + 2), mvn_L = if (prior == "mvn") t(chol(mvn$S)) else diag(K + 2))
  td <- if (prior == "horseshoe") 14 else 12
  ctl <- list(adapt_delta = if (prior == "horseshoe") 0.999 else 0.95, max_treedepth = td)
  # optional initialization at the prior mean (used for the informative updating priors; avoids chains starting at extreme scale
  # values, where the gamma survival function is slow to evaluate). The posterior is unaffected.
  ini <- "random"
  if (init_at_prior) { th0 <- if (prior == "mvn") mvn$m else c(mu_prior[1], rep(0, K), ls_prior[1])
    ini <- function() list(mu = th0[1], z = if (K > 0) th0[2:(K + 1)] else numeric(0), log_sigma = th0[K + 2]) }
  f <- sampling(STAN_EXT, data = sd, chains = mcmc$chains, warmup = mcmc$warmup, iter = mcmc$iter, seed = mcmc$seed, refresh = 0, control = ctl, init = ini)
  if (length(f@sim) == 0 || f@sim$chains < mcmc$chains || length(f@sim$samples) < mcmc$chains)
    f <- sampling(STAN_EXT, data = sd, chains = mcmc$chains, warmup = mcmc$warmup, iter = mcmc$iter, seed = mcmc$seed, refresh = 0, control = ctl, init = 0)
  ex <- rstan::extract(f, pars = c("mu", "beta", "log_sigma", "log_lik"), permuted = TRUE)
  B <- if (K > 0) matrix(ex$beta, ncol = K) else matrix(0, length(ex$mu), 0)
  Bo <- if (K > 0) sweep(B, 2, scl, "/") else B; mu_o <- ex$mu - if (K > 0) as.numeric(B %*% (ctr / scl)) else 0
  draws <- cbind(mu = mu_o, Bo, log_sigma = ex$log_sigma); colnames(draws) <- c("(Intercept)", colnames(X), "log_sigma")
  out <- list(fam = fam, prior = prior, draws = draws, zdraws = cbind(mu = ex$mu, B, log_sigma = ex$log_sigma), ctr = ctr, scl = scl,
    terms = colnames(X), diag = mcmc_diag(f, max_td = td))
  if (loo) { lo <- suppressWarnings(loo::loo(ex$log_lik, r_eff = loo::relative_eff(exp(as.array(f, pars = "log_lik"))))); out$loo_obj <- lo
    out$elpd <- lo$estimates["elpd_loo", ]; out$pareto_k_bad <- sum(lo$diagnostics$pareto_k > 0.7) }
  if (keep_fit) out$fit <- f
  out }

# survival draws for gamma, log-logistic, Weibull and log-normal AFT models (rows: draws, cols: patients, slices: times)
surv_ext <- function(M, X, grid, ndraw = 1000, offset = NULL) {
  if (M$fam %in% c("gamma", "loglogistic")) return(surv_draws(M, X, grid, ndraw, offset))
  D <- M$draws; idx <- unique(round(seq(1, nrow(D), length.out = min(ndraw, nrow(D))))); out <- array(NA, c(length(idx), nrow(X), length(grid)))
  for (k in seq_along(idx)) { th <- D[idx[k], ]; eta <- th[1] + (if (ncol(X)) as.numeric(X %*% th[2:(ncol(X) + 1)]) else 0) + (if (is.null(offset)) 0 else offset)
    s <- exp(th[length(th)]); w <- outer(-eta, log(grid), "+") / s
    out[k, , ] <- if (M$fam == "weibull") exp(-exp(w)) else pnorm(w, lower.tail = FALSE) }
  out }
