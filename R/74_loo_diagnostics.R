# 74_loo_diagnostics.R : PSIS-LOO reliability diagnostics (Pareto k) for every ELPD reported in the paper.
#   (a) primary fits (3 models x vague/horseshoe): pointwise log-likelihood recomputed from the saved posterior draws
#       (results/main/fits.rds); draws are pooled, so relative efficiencies are set to 1 (this affects only the MCSE, not k).
#   (b) distributional-family fits and (c) full-candidate horseshoe fits: refitted exactly as in 70_model_uncertainty.R
#       (same data, priors, seed and MCMC settings) and their ELPD compared with the stored values.
#   Thresholds (loo 2.x): k <= 0.5 good, 0.5-0.7 acceptable, > 0.7 unreliable (exact refits would be needed).
source("R/utils_ext.R"); D <- readRDS("data/_bayes_data.rds"); FITS <- readRDS("results/main/fits.rds"); MU <- fromJSON("results/main/model_uncertainty.json")
MCS <- list(chains = 4, warmup = 1000, iter = 2500, seed = 2024)
ksum <- function(lo) { k <- lo$diagnostics$pareto_k; list(elpd = unname(lo$estimates["elpd_loo", ]), k_max = max(k), n_k_05_07 = sum(k > 0.5 & k <= 0.7), n_k_gt07 = sum(k > 0.7), n = length(k), p_loo = unname(lo$estimates["p_loo", 1])) }
ll_draws <- function(M, X, t, d) { Dm <- M$draws; eta <- Dm[, 1] + Dm[, 2:(ncol(X) + 1), drop = FALSE] %*% t(X); s <- exp(Dm[, ncol(Dm)])
  if (M$fam == "gamma") { a <- 1 / s^2; r <- exp(-eta) / s^2
    out <- matrix(NA, nrow(Dm), length(t)); for (i in seq_along(t)) out[, i] <- if (d[i] == 1) dgamma(t[i], a, rate = r[, i], log = TRUE) else pgamma(t[i], a, rate = r[, i], lower.tail = FALSE, log.p = TRUE); return(out) }
  w <- sweep(-eta, 2, log(t), "+") / s; out <- matrix(NA, nrow(Dm), length(t))
  for (i in seq_along(t)) out[, i] <- if (d[i] == 1) -log(s) - log(t[i]) + w[, i] - 2 * log1p(exp(w[, i])) else -log1p(exp(w[, i]))
  out }
R <- list()
spec <- list(OS = list(data = D$os_dev, time = "time", ev = function(d) d$status, SEL = OS_SEL, spec = SPEC$OS),
             F  = list(data = D$cr_dev, time = "ctime", ev = function(d) as.integer(d$cause == 1), SEL = F_SEL, spec = SPEC$F),
             D  = list(data = D$cr_dev, time = "ctime", ev = function(d) as.integer(d$cause == 2), SEL = D_SEL, spec = SPEC$D))
for (m in names(spec)) for (pr in c("vague", "horseshoe")) { s <- spec[[m]]; X <- design(s$data, s$SEL, s$spec)
  ll <- ll_draws(FITS[[m]][[pr]], X, s$data[[s$time]], s$ev(s$data)); R$primary[[paste(m, pr)]] <- ksum(suppressWarnings(loo(ll, r_eff = rep(1, ncol(ll))))) }
print(str(R$primary))
os <- D$os_dev; cr <- D$cr_dev; Xo <- design(os, OS_SEL, SPEC$OS); XF <- design(cr, F_SEL, SPEC$F)
for (f in c("gamma", "weibull", "lognormal", "loglogistic")) { cat("fam", f, "\n")
  M <- fit_ext(os$time, os$status, Xo, f, "normal", sd_beta = 10, mcmc = MCS); R$fam_os[[f]] <- ksum(M$loo_obj); rm(M)
  M <- fit_ext(cr$ctime, as.integer(cr$cause == 1), XF, f, "normal", sd_beta = 10, mcmc = MCS); R$fam_f[[f]] <- ksum(M$loo_obj); rm(M); gc() }
R$fam_os_stored_elpd <- MU$fam_os$elpd; R$fam_f_stored_elpd <- MU$fam_f$elpd
cat("full OS\n"); M <- fit_ext(os$time, os$status, design(os, CANDS, SPEC$OS), "gamma", "horseshoe", hs_p0 = 3, mcmc = MCS); R$full_os <- ksum(M$loo_obj); R$full_os$stored_elpd <- MU$full_os$elpd; rm(M); gc()
cat("full F\n"); M <- fit_ext(cr$ctime, as.integer(cr$cause == 1), design(cr, CANDS, SPEC$F), "loglogistic", "horseshoe", hs_p0 = 3, mcmc = MCS); R$full_f <- ksum(M$loo_obj); R$full_f$stored_elpd <- MU$full_f$elpd; rm(M)
write_json(R, "results/main/loo_diagnostics.json", auto_unbox = TRUE, digits = 6, pretty = TRUE); cat("74 done\n"); str(R)
