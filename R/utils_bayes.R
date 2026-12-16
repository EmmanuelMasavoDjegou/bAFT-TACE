# utils_bayes.R : data, design matrices, Bayesian AFT fitting (rstan), posterior predictive survival and cumulative incidence.
suppressMessages({library(rstan); library(loo); library(jsonlite)})
source("R/utils_cr.R"); source("R/utils_flexsurv.R"); source("R/utils_metrics.R")
rstan_options(auto_write = TRUE); options(mc.cores = 2)
STAN <- readRDS("stan/aft_compiled.rds")
MCMC <- list(chains = 4, warmup = 1000, iter = 3500, seed = 2024)     # 4 x 2500 = 10,000 posterior draws after burn-in

# ---------- pre-specified model structures (selected in the development cohort by a four-step likelihood-ratio strategy,
#            fractional polynomials and AIC; fixed before any Bayesian analysis) ----------
AFP_SPEC <- list(afp = list(base = "lafp", form = "FP2", powers = c(-0.5, 0), scale = 1e5))
OS_SEL <- c("lafp", "alb", "lbili", "lcr", "hgb", "size", "smoking", "multi", "varices", "dm")          # overall survival, gamma AFT
F_SEL  <- c("age", "lafp", "lbili", "size", "smoking", "multi")                                         # TACE failure, log-logistic AFT
D_SEL  <- c("lafp", "alb", "lcr", "hgb", "size", "dm", "varices", "smoking", "multi", "lbili")          # death without failure, gamma AFT
SPEC <- list(OS = AFP_SPEC, F = AFP_SPEC, D = list())
design <- function(df, SEL, spec) as.matrix(make_X(df, SEL, spec))

# ---------- data: overall survival (time, status) and competing risks (ctime, cause) on the same patients ----------
build_data <- function() {
  d <- add_raw(cr_raw()); raw <- as.data.frame(read_excel("data/hcc_workbook.xlsx", .name_repair = "minimal")); names(raw) <- trimws(names(raw))
  tace <- as.Date(raw[["Date of first TACE"]]); dead <- raw$dead == 1
  endd <- as.Date(ifelse(dead, as.Date(raw[["date of death"]]), as.Date(raw[["last date of fu"]])), origin = "1970-01-01")
  d$tace_date <- tace[as.numeric(endd - tace) > 0]
  dev_raw <- d[d$period == "dev", ]; val_raw <- d[d$period == "val", ]
  os_dev <- add_raw(impute_train(dev_raw, seed = 11)); os_val <- add_raw(impute_test(dev_raw, val_raw, seed = 12))   # outcome: death
  cr_dev <- add_raw(impute_train_cr(dev_raw, seed = 21)); cr_val <- add_raw(impute_test(dev_raw, val_raw, seed = 12)) # outcome: failure/death
  list(os_dev = os_dev, os_val = os_val, cr_dev = cr_dev, cr_val = cr_val, dev_raw = dev_raw, val_raw = val_raw) }

# ---------- Bayesian fit; covariates standardized with the development means/SDs, results returned on the original scale ----------
hs_tau0 <- function(K, n, p0 = 3) p0 / (K - p0) / sqrt(n)
fit_bayes <- function(time, status, X, fam = c("gamma", "loglogistic"), prior = c("vague", "horseshoe", "mvn"), ctr = NULL, scl = NULL,
                      offset = NULL, mu_prior = c(0, 10), ls_prior = c(0, 10), sd_beta = 10, mvn = NULL, mcmc = MCMC) {
  fam <- match.arg(fam); prior <- match.arg(prior); K <- ncol(X); N <- length(time)
  if (K > 0) { if (is.null(ctr)) ctr <- colMeans(X); if (is.null(scl)) scl <- apply(X, 2, sd); Z <- sweep(sweep(X, 2, ctr), 2, scl, "/") } else Z <- matrix(0, N, 0)
  if (is.null(offset)) offset <- rep(0, N)
  sd <- list(N = N, K = K, X = Z, t = time, d = as.integer(status), offset = offset, fam = ifelse(fam == "gamma", 1L, 2L),
    prior_type = switch(prior, vague = 1L, horseshoe = 2L, mvn = 3L), sd_beta = sd_beta, mu_m = mu_prior[1], mu_s = mu_prior[2], ls_m = ls_prior[1], ls_s = ls_prior[2],
    hs_tau0 = if (K > 3) hs_tau0(K, N) else 1, hs_slab_scale = 2, hs_slab_df = 4, hs_nu = 1,
    mvn_m = if (prior == "mvn") mvn$m else rep(0, K + 2), mvn_L = if (prior == "mvn") t(chol(mvn$S)) else diag(K + 2))
  ctl <- list(adapt_delta = if (prior == "horseshoe") 0.999 else 0.95, max_treedepth = if (prior == "horseshoe") 14 else 12)
  f <- sampling(STAN, data = sd, chains = mcmc$chains, warmup = mcmc$warmup, iter = mcmc$iter, seed = mcmc$seed, refresh = 0, control = ctl)
  # if any chain failed to initialize (random inits in (-2, 2) can give overflow), refit all chains from zero
  if (length(f@sim) == 0 || f@sim$chains < mcmc$chains || length(f@sim$samples) < mcmc$chains)
    f <- sampling(STAN, data = sd, chains = mcmc$chains, warmup = mcmc$warmup, iter = mcmc$iter, seed = mcmc$seed, refresh = 0, control = ctl, init = 0)
  ex <- rstan::extract(f, pars = c("mu", "beta", "log_sigma", "log_lik"), permuted = TRUE)
  B <- if (K > 0) matrix(ex$beta, ncol = K) else matrix(0, length(ex$mu), 0)
  Bo <- if (K > 0) sweep(B, 2, scl, "/") else B; mu_o <- ex$mu - if (K > 0) as.numeric(B %*% (ctr / scl)) else 0
  draws <- cbind(mu = mu_o, Bo, log_sigma = ex$log_sigma); colnames(draws) <- c("(Intercept)", colnames(X), "log_sigma")
  zdraws <- cbind(mu = ex$mu, B, log_sigma = ex$log_sigma)                            # standardized scale (for use as an informative prior)
  sm <- summary(f, pars = c("mu", "beta", "log_sigma"))$summary
  sp <- get_sampler_params(f, inc_warmup = FALSE); div <- sum(sapply(sp, function(x) sum(x[, "divergent__"])))
  ll <- ex$log_lik; w <- suppressWarnings(waic(ll)); lo <- suppressWarnings(loo(ll))
  list(fam = fam, prior = prior, draws = draws, zdraws = zdraws, ctr = ctr, scl = scl, terms = colnames(X), offset_used = any(offset != 0),
    diag = list(rhat_max = max(sm[, "Rhat"]), ess_min = min(sm[, "n_eff"]), divergences = div, n_draws = nrow(draws)),
    waic = w$estimates, loo = lo$estimates, loo_obj = lo, fit = f) }

# posterior draws -> survival probabilities on a grid for new patients (Collett Section 16.7: posterior predictive distribution)
surv_draws <- function(M, X, grid, ndraw = 1000, offset = NULL) {
  D <- M$draws; idx <- unique(round(seq(1, nrow(D), length.out = min(ndraw, nrow(D)))))
  out <- array(NA, c(length(idx), nrow(X), length(grid)))
  for (k in seq_along(idx)) { th <- D[idx[k], ]; eta <- th[1] + (if (ncol(X)) as.numeric(X %*% th[2:(ncol(X) + 1)]) else 0) + (if (is.null(offset)) 0 else offset)
    s <- exp(th[length(th)])
    out[k, , ] <- if (M$fam == "gamma") matrix(pgamma(rep(grid, each = nrow(X)), shape = 1 / s^2, scale = s^2 * exp(eta), lower.tail = FALSE), nrow(X))
      else 1 / (1 + exp(outer(-eta, log(grid), "+") / s)) }
  out }
# cumulative incidence of failure from the two cause-specific posteriors (draws paired at random; the likelihood factorizes by cause)
cif_draws <- function(MF, MD, XF, XD, grid, ndraw = 1000, step = 0.25, offF = NULL, offD = NULL) {
  u <- seq(step, max(grid), by = step); S1 <- surv_draws(MF, XF, u, ndraw, offF); set.seed(7); S2 <- surv_draws(MD, XD, u, ndraw, offD)
  S2 <- S2[sample(dim(S2)[1]), , , drop = FALSE]; nd <- min(dim(S1)[1], dim(S2)[1]); out <- array(NA, c(nd, nrow(XF), length(grid)))
  for (k in seq_len(nd)) { s1 <- S1[k, , ]; s2 <- S2[k, , ]; S <- s1 * s2; Sm <- cbind(1, S[, -ncol(S), drop = FALSE])
    dH1 <- -t(apply(log(cbind(1, s1)), 1, diff)); inc <- Sm * dH1; inc[!is.finite(inc)] <- 0; F1 <- t(apply(inc, 1, cumsum)); out[k, , ] <- F1[, match(grid, u), drop = FALSE] }
  out }
post_summ <- function(A) list(mean = apply(A, c(2, 3), mean), lo = apply(A, c(2, 3), quantile, 0.025), hi = apply(A, c(2, 3), quantile, 0.975))
# maximum likelihood fits with the same structures (classical reference)
fit_ml <- function(time, status, X, fam) { DD <- data.frame(time = time, status = status, X, check.names = FALSE)
  if (fam == "gamma") { m <- fit_gg(DD, colnames(X), "gamma"); list(par = m$par, se = m$se, loglik = m$loglik, fam = "gamma",
      S = function(Xn, grid) { eta <- m$par[1] + as.numeric(Xn %*% m$par[2:(ncol(X) + 1)]); s <- m$sigma; matrix(pgamma(rep(grid, each = nrow(Xn)), shape = 1 / s^2, scale = s^2 * exp(eta), lower.tail = FALSE), nrow(Xn)) }) }
  else { m <- survreg(Surv(time, status) ~ ., data = DD, dist = "loglogistic"); b <- coef(m); s <- m$scale
    list(par = c(b, log_sigma = log(s)), se = sqrt(diag(vcov(m))), loglik = m$loglik[2], fam = "loglogistic",
      S = function(Xn, grid) { eta <- b[1] + as.numeric(Xn %*% b[-1]); 1 / (1 + exp(outer(-eta, log(grid), "+") / s)) }) } }
ml_cif <- function(mf, md, XF, XD, grid, step = 0.25) { u <- seq(step, max(grid), by = step); s1 <- mf$S(XF, u); s2 <- md$S(XD, u); S <- s1 * s2
  Sm <- cbind(1, S[, -ncol(S), drop = FALSE]); dH1 <- -t(apply(log(cbind(1, s1)), 1, diff)); inc <- Sm * dH1; inc[!is.finite(inc)] <- 0
  F1 <- t(apply(inc, 1, cumsum)); F1[, match(grid, u), drop = FALSE] }
tr_summary <- function(M, unit = NULL) { D <- M$draws[, -c(1, ncol(M$draws)), drop = FALSE]
  if (!is.null(unit)) D <- sweep(D, 2, unit[colnames(D)], "*")
  data.frame(term = colnames(D), TR_median = apply(exp(D), 2, median), lo = apply(exp(D), 2, quantile, .025), hi = apply(exp(D), 2, quantile, .975),
    p_shorter = colMeans(D < 0), row.names = NULL) }
