# 70_model_uncertainty.R : uncertainty in the model structure inherited from the classical analyses (secondary analysis).
#   (a) Distributional family: overall survival and the cause-specific failure model refitted as gamma, Weibull, log-normal and
#       log-logistic AFT models (vague prior, same predictors); PSIS-LOO, stacking and pseudo-BMA+ weights (Yao et al. 2018),
#       temporal validation of each family and of the stacked predictive distribution. For failure the cumulative incidence is
#       linear in the cause-specific density of failure, so the stacked CIF is the weighted mean of the family-specific CIFs.
#   (b) Predictor selection: regularized horseshoe models containing all 19 pre-specified candidates (AFP as the selected FP2)
#       for overall survival and for failure, as an alternative to conditioning on the selected predictors.
source("R/utils_ext.R"); suppressMessages(library(riskRegression)); set.seed(70)
D <- readRDS("data/_bayes_data.rds"); FITS <- readRDS("results/main/fits.rds"); MCS <- list(chains = 4, warmup = 1000, iter = 2500, seed = 2024)
FAMS <- c("gamma", "weibull", "lognormal", "loglogistic"); R <- list()
os <- D$os_dev; val <- D$os_val; Xo <- design(os, OS_SEL, SPEC$OS); Xv <- design(val, OS_SEL, SPEC$OS); dd <- data.frame(time = val$time, status = val$status)
cr <- D$cr_dev; cv <- D$cr_val; XF <- design(cr, F_SEL, SPEC$F); XFv <- design(cv, F_SEL, SPEC$F); XDv <- design(cv, D_SEL, SPEC$D)
os_perf <- function(S) c(C24 = cindex(S, dd, 24), IBS = mean(ibs_contrib(S, dd)), OE12 = oe_ratio(S, dd, 12), OE24 = oe_ratio(S, dd, 24), SL24 = cal_slope(S, dd, 24))
cr_perf <- function(Fm) { q <- quick_perf(Fm[, 2, drop = FALSE], cv, 24); c(AUC24 = unname(q["AUC"]), Brier24 = unname(q["Brier"]), IPA24 = unname(q["IPA"]),
  OE12 = aj_cif(cv, 12) / mean(Fm[, 1]), OE24 = aj_cif(cv, 24) / mean(Fm[, 2]), SL24 = cal_slope_cr(Fm[, 2], cv, 24)) }
# cumulative incidence with a failure model of any family (death model: primary gamma, vague prior)
cif_ext <- function(MF, MD, XF, XD, grid, ndraw = 1000, step = 0.25) {
  u <- round(seq(step, max(grid), by = step), 8); S1 <- surv_ext(MF, XF, u, ndraw); set.seed(7); S2 <- surv_draws(MD, XD, u, ndraw)
  S2 <- S2[sample(dim(S2)[1]), , , drop = FALSE]; nd <- min(dim(S1)[1], dim(S2)[1]); out <- array(NA, c(nd, nrow(XF), length(grid))); j <- match(round(grid, 8), u)
  for (k in seq_len(nd)) out[k, , ] <- cif_grid(matrix(S1[k, , ], nrow(XF)), matrix(S2[k, , ], nrow(XF)))[, j, drop = FALSE]
  out }
# ---------------- (a) families ----------------
LO <- list(); SV <- list(); LOF <- list(); FV <- list(); MDf <- list()
for (f in FAMS) { cat("OS", f, "\n"); M <- fit_ext(os$time, os$status, Xo, f, "normal", sd_beta = 10, mcmc = MCS); LO[[f]] <- M$loo_obj
  SV[[f]] <- apply(surv_ext(M, Xv, 1:48, 1000), c(2, 3), mean); MDf[[paste("OS", f)]] <- M$diag[c("rhat_max", "ess_bulk_min", "divergences")]
  R$fam_os_coef[[f]] <- tr_summary(M); R$fam_os_sigma[[f]] <- median(exp(M$draws[, "log_sigma"])); R$fam_os_pk[[f]] <- M$pareto_k_bad; rm(M)
  cat("F", f, "\n"); M <- fit_ext(cr$ctime, as.integer(cr$cause == 1), XF, f, "normal", sd_beta = 10, mcmc = MCS); LOF[[f]] <- M$loo_obj
  FV[[f]] <- apply(cif_ext(M, FITS$D$vague, XFv, XDv, c(12, 24)), c(2, 3), mean); MDf[[paste("F", f)]] <- M$diag[c("rhat_max", "ess_bulk_min", "divergences")]
  R$fam_f_coef[[f]] <- tr_summary(M); R$fam_f_pk[[f]] <- M$pareto_k_bad; rm(M); gc() }
wts <- function(L) list(stacking = as.numeric(loo_model_weights(L, method = "stacking")), pbma = as.numeric(loo_model_weights(L, method = "pseudobma", BB = TRUE)))
lc <- function(L) { z <- loo_compare(L); data.frame(model = names(L)[as.integer(sub("model", "", rownames(z)))], elpd_diff = z[, "elpd_diff"], se_diff = z[, "se_diff"], row.names = NULL) }
R$fam_os <- list(elpd = sapply(LO, function(z) z$estimates["elpd_loo", 1]), compare = lc(LO), weights = wts(LO), diag = MDf[grep("^OS", names(MDf))])
R$fam_f <- list(elpd = sapply(LOF, function(z) z$estimates["elpd_loo", 1]), compare = lc(LOF), weights = wts(LOF), diag = MDf[grep("^F", names(MDf))])
w <- R$fam_os$weights$stacking; SV$stacked <- Reduce(`+`, Map(`*`, SV[FAMS], w)); wf <- R$fam_f$weights$stacking; FV$stacked <- Reduce(`+`, Map(`*`, FV[FAMS], wf))
R$fam_os$validation <- t(sapply(SV, os_perf)); R$fam_f$validation <- t(sapply(FV, cr_perf))
R$fam_os$maxabs_vs_gamma_S24 <- sapply(SV, function(S) max(abs(S[, 24] - SV$gamma[, 24])))
R$fam_f$maxabs_vs_ll_F24 <- sapply(FV, function(F) max(abs(F[, 2] - FV$loglogistic[, 2])))
# ---------------- (b) all 19 candidates with the regularized horseshoe ----------------
ALL <- CANDS; Xa <- design(os, ALL, SPEC$OS); Xav <- design(val, ALL, SPEC$OS)
cat("OS full horseshoe\n"); Ma <- fit_ext(os$time, os$status, Xa, "gamma", "horseshoe", hs_p0 = 3, mcmc = MCS)
Sa <- apply(surv_draws(Ma, Xav, 1:48, 1000), c(2, 3), mean)
zs <- function(M) { Z <- M$zdraws[, -c(1, ncol(M$zdraws)), drop = FALSE]; colnames(Z) <- M$terms
  data.frame(term = M$terms, TR_sd = apply(exp(Z), 2, median), lo = apply(exp(Z), 2, quantile, .025), hi = apply(exp(Z), 2, quantile, .975),
    p_nonneg = colMeans(abs(Z) > log(1.05)), selected = M$terms %in% colnames(design(os[1:5, ], OS_SEL, SPEC$OS)), row.names = NULL) }
R$full_os <- list(tr = zs(Ma), diag = Ma$diag[c("rhat_max", "ess_bulk_min", "ess_tail_min", "divergences", "treedepth_hits", "ebfmi_min")], elpd = Ma$elpd,
  validation = rbind(selected_horseshoe = os_perf(apply(surv_draws(FITS$OS$horseshoe, Xv, 1:48, 1000), c(2, 3), mean)), full_horseshoe = os_perf(Sa)))
rm(Ma); gc()
Xfa <- design(cr, ALL, SPEC$F); Xfav <- design(cv, ALL, SPEC$F)
cat("F full horseshoe\n"); Mf <- fit_ext(cr$ctime, as.integer(cr$cause == 1), Xfa, "loglogistic", "horseshoe", hs_p0 = 3, mcmc = MCS)
zf <- zs(Mf); zf$selected <- zf$term %in% colnames(design(cr[1:5, ], F_SEL, SPEC$F))
Ff <- apply(cif_ext(Mf, FITS$D$vague, Xfav, XDv, c(12, 24)), c(2, 3), mean); Fs <- apply(cif_draws(FITS$F$horseshoe, FITS$D$vague, XFv, XDv, c(12, 24)), c(2, 3), mean)
R$full_f <- list(tr = zf, diag = Mf$diag[c("rhat_max", "ess_bulk_min", "ess_tail_min", "divergences", "treedepth_hits", "ebfmi_min")], elpd = Mf$elpd,
  validation = rbind(selected_horseshoe = cr_perf(Fs), full_horseshoe = cr_perf(Ff)))
R$elpd_selected_horseshoe <- fromJSON("results/main/fits.json")[c("OS", "F")] |> lapply(function(z) z$loo$horseshoe)
write_json(R, "results/main/model_uncertainty.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("70 done\n"); print(R$fam_os[c("compare", "weights")]); print(R$fam_os$validation, digits = 3); print(R$fam_f[c("compare", "weights")]); print(R$fam_f$validation, digits = 3)
print(R$full_os$tr, digits = 3); print(R$full_f$tr, digits = 3); print(R$full_os$validation, digits = 3); print(R$full_f$validation, digits = 3)
