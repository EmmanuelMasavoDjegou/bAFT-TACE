# 61_fit_models.R : maximum likelihood and Bayesian fits (vague and regularized-horseshoe priors) in the development cohort
#   OS : gamma AFT for overall survival;  F : log-logistic AFT for the cause-specific hazard of TACE failure;
#   D  : gamma AFT for the cause-specific hazard of death without failure (deaths/failures of the other type censored, Collett 12.4.1)
source("R/utils_bayes.R"); D <- readRDS("data/_bayes_data.rds"); FITS <- list(); R <- list()
spec <- list(OS = list(data = D$os_dev, time = "time", ev = function(d) d$status, SEL = OS_SEL, spec = SPEC$OS, fam = "gamma"),
             F  = list(data = D$cr_dev, time = "ctime", ev = function(d) as.integer(d$cause == 1), SEL = F_SEL, spec = SPEC$F, fam = "loglogistic"),
             D  = list(data = D$cr_dev, time = "ctime", ev = function(d) as.integer(d$cause == 2), SEL = D_SEL, spec = SPEC$D, fam = "gamma"))
for (m in names(spec)) { s <- spec[[m]]; X <- design(s$data, s$SEL, s$spec); tt <- s$data[[s$time]]; ev <- s$ev(s$data)
  ml <- fit_ml(tt, ev, X, s$fam); FITS[[m]] <- list(ML = ml, X_terms = colnames(X))
  for (pr in c("vague", "horseshoe")) { cat(m, pr, "\n"); M <- fit_bayes(tt, ev, X, s$fam, pr); M$fit <- NULL; FITS[[m]][[pr]] <- M }
  cmp <- data.frame(term = c("(Intercept)", colnames(X), "log_sigma"), ML = unname(ml$par), ML_se = unname(c(ml$se[seq_len(length(ml$par))])))
  for (pr in c("vague", "horseshoe")) { Dr <- FITS[[m]][[pr]]$draws; cmp[[paste0(pr, "_median")]] <- apply(Dr, 2, median); cmp[[paste0(pr, "_lo")]] <- apply(Dr, 2, quantile, .025)
    cmp[[paste0(pr, "_hi")]] <- apply(Dr, 2, quantile, .975); cmp[[paste0(pr, "_sd")]] <- apply(Dr, 2, sd) }
  R[[m]] <- list(coef = cmp, diag = lapply(FITS[[m]][c("vague", "horseshoe")], `[[`, "diag"),
    waic = lapply(FITS[[m]][c("vague", "horseshoe")], function(z) z$waic["waic", ]), loo = lapply(FITS[[m]][c("vague", "horseshoe")], function(z) z$loo["elpd_loo", ]),
    p_waic = lapply(FITS[[m]][c("vague", "horseshoe")], function(z) z$waic["p_waic", 1]), n_par = ncol(X) + 2,
    loo_compare = { lc <- loo_compare(FITS[[m]]$vague$loo_obj, FITS[[m]]$horseshoe$loo_obj); data.frame(model = c("vague", "horseshoe")[as.integer(sub("model", "", rownames(lc)))], lc[, 1:2], row.names = NULL) },
    tr_vague = tr_summary(FITS[[m]]$vague), tr_horseshoe = tr_summary(FITS[[m]]$horseshoe)) }
for (m in names(FITS)) for (pr in c("vague", "horseshoe")) FITS[[m]][[pr]]$loo_obj <- NULL
saveRDS(FITS, "results/main/fits.rds")
# trace plots for the overall-survival model under the vague prior (Collett Figure 16.5)
write_json(R, "results/main/fits.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("61 done\n"); for (m in names(R)) { cat("\n==", m, "\n"); print(R[[m]]$coef[, c("term", "ML", "vague_median", "horseshoe_median", "horseshoe_lo", "horseshoe_hi")], digits = 3); str(R[[m]]$diag); print(R[[m]]$loo_compare); print(unlist(R[[m]]$p_waic)) }
