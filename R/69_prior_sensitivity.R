# 69_prior_sensitivity.R : prior sensitivity audit (secondary analysis; the primary priors are those of 61_fit_models.R).
#   Priors on the standardized regression coefficients (intercept and log sigma keep N(0, 10^2) throughout):
#     vague     N(0, 10^2)                         primary
#     normal1   N(0, 1)                            weakly informative: 95% prior range of the time ratio per SD 0.14-7.1
#     student   Student-t(3, 0, 0.5)               moderately informative, heavy tails: 95% range 0.20-4.9 per SD
#     horseshoe regularized horseshoe, p0 = 3, slab scale 2, slab df 4   primary
#     hs_sparse regularized horseshoe, p0 = 1, slab scale 2               stronger global shrinkage
#     hs_slab1  regularized horseshoe, p0 = 6, slab scale 1               weaker global shrinkage, tighter slab
#   For each prior: posterior time ratios of the three models, MCMC diagnostics, LOO, temporal validation, individual
#   credible-interval widths and threshold classification, and the RQ2 quantities for age, bilirubin and INR.
#   Prior predictive check: implied median survival of the development patients under each prior.
source("R/utils_ext.R"); suppressMessages(library(riskRegression)); set.seed(69)
D <- readRDS("data/_bayes_data.rds"); FITS <- readRDS("results/main/fits.rds")
MCS <- list(chains = 4, warmup = 1000, iter = 2500, seed = 2024)
PRI <- list(vague = list(prior = "normal", sd_beta = 10), normal1 = list(prior = "normal", sd_beta = 1),
            student = list(prior = "student", sd_beta = 0.5, t_df = 3), horseshoe = list(prior = "horseshoe", hs_p0 = 3, hs_slab_scale = 2),
            hs_sparse = list(prior = "horseshoe", hs_p0 = 1, hs_slab_scale = 2), hs_slab1 = list(prior = "horseshoe", hs_p0 = 6, hs_slab_scale = 1))
NEW <- c("normal1", "student", "hs_sparse", "hs_slab1")
fitp <- function(time, ev, X, fam, p) do.call(fit_ext, c(list(time = time, status = ev, X = X, fam = fam, mcmc = MCS), p))
spec <- list(OS = list(data = D$os_dev, time = "time", ev = function(d) d$status, SEL = OS_SEL, spec = SPEC$OS, fam = "gamma"),
             F  = list(data = D$cr_dev, time = "ctime", ev = function(d) as.integer(d$cause == 1), SEL = F_SEL, spec = SPEC$F, fam = "loglogistic"),
             D  = list(data = D$cr_dev, time = "ctime", ev = function(d) as.integer(d$cause == 2), SEL = D_SEL, spec = SPEC$D, fam = "gamma"))
R <- list(priors = PRI); FP <- list()
# ---------------- primary-structure models under the four new priors ----------------
for (m in names(spec)) { s <- spec[[m]]; X <- design(s$data, s$SEL, s$spec); FP[[m]] <- list(vague = FITS[[m]]$vague, horseshoe = FITS[[m]]$horseshoe)
  for (pr in NEW) { cat(m, pr, "\n"); M <- fitp(s$data[[s$time]], s$ev(s$data), X, s$fam, PRI[[pr]]); M$loo_obj <- NULL; FP[[m]][[pr]] <- M } }
R$tr <- lapply(FP, function(L) lapply(L, function(M) tr_summary(M)))
R$diag <- lapply(FP, function(L) lapply(L[NEW], function(M) M$diag[c("rhat_max", "ess_bulk_min", "ess_tail_min", "divergences", "treedepth_hits", "ebfmi_min")]))
R$elpd <- lapply(FP, function(L) lapply(L[NEW], function(M) M$elpd))
R$elpd_primary <- fromJSON("results/main/fits.json")[c("OS", "F", "D")] |> lapply(function(z) z$loo)
# ---------------- temporal validation and individual uncertainty under each prior ----------------
val <- D$os_val; Xv <- design(val, OS_SEL, SPEC$OS); dd <- data.frame(time = val$time, status = val$status)
cv <- D$cr_val; XF <- design(cv, F_SEL, SPEC$F); XD <- design(cv, D_SEL, SPEC$D)
classify <- function(p) c(confident_below = sum(p <= 0.1), uncertain = sum(p > 0.1 & p < 0.9), confident_above = sum(p >= 0.9))
VAL <- list()
for (pr in names(PRI)) { cat("validation", pr, "\n")
  A <- surv_draws(FP$OS[[pr]], Xv, 1:48, 1000); S <- apply(A, c(2, 3), mean); s24 <- A[, , 24]
  C <- cif_draws(FP$F[[pr]], FP$D[[pr]], XF, XD, c(12, 24), 1000); Fm <- apply(C, c(2, 3), mean); f24 <- C[, , 2]; q <- quick_perf(Fm[, 2, drop = FALSE], cv, 24)
  VAL[[pr]] <- list(os = c(C24 = cindex(S, dd, 24), IBS = mean(ibs_contrib(S, dd)), OE24 = oe_ratio(S, dd, 24), SL24 = cal_slope(S, dd, 24), SD_risk24 = sd(1 - S[, 24])),
    cr = c(AUC24 = unname(q["AUC"]), Brier24 = unname(q["Brier"]), IPA24 = unname(q["IPA"]), OE24 = aj_cif(cv, 24) / mean(Fm[, 2]), SL24 = cal_slope_cr(Fm[, 2], cv, 24), SD_F24 = sd(Fm[, 2])),
    width = c(os24 = median(apply(s24, 2, quantile, .975) - apply(s24, 2, quantile, .025)), cr24 = median(apply(f24, 2, quantile, .975) - apply(f24, 2, quantile, .025))),
    class_os = classify(colMeans(s24 < 0.5)), class_cr = classify(colMeans(f24 > 0.4)),
    s24_mean = colMeans(s24), f24_mean = colMeans(f24)) }
R$validation <- lapply(VAL, function(v) v[c("os", "cr", "width", "class_os", "class_cr")])
# change in individual predictions relative to the vague prior (percentage points)
R$indiv_change <- lapply(VAL, function(v) c(os24_maxabs = max(abs(v$s24_mean - VAL$vague$s24_mean)), os24_medabs = median(abs(v$s24_mean - VAL$vague$s24_mean)),
  cr24_maxabs = max(abs(v$f24_mean - VAL$vague$f24_mean)), cr24_medabs = median(abs(v$f24_mean - VAL$vague$f24_mean))))
# ---------------- RQ2 (age, bilirubin, INR) under every prior ----------------
UNIT <- c(age = 10, lbili = log(2), inr = 0.2); ROPE <- c(0.95, 1.05)
prob_tab <- function(M, vars, rope = ROPE) do.call(rbind, lapply(vars, function(v) { tr <- exp(M$draws[, v] * UNIT[[v]])
  data.frame(var = v, TR = median(tr), lo = quantile(tr, .025), hi = quantile(tr, .975), p_shorter = mean(tr < 1), p_negligible = mean(tr > rope[1] & tr < rope[2]), row.names = NULL) }))
os <- D$os_dev; cr <- D$cr_dev; Xo <- design(os, c(OS_SEL, "age", "inr"), SPEC$OS); Xf <- design(cr, c(F_SEL, "inr"), SPEC$F); RQ2 <- list(); RQ2D <- list()
for (pr in names(PRI)) { cat("RQ2", pr, "\n")
  Mo <- fitp(os$time, os$status, Xo, "gamma", PRI[[pr]]); Mf <- fitp(cr$ctime, as.integer(cr$cause == 1), Xf, "loglogistic", PRI[[pr]])
  RQ2[[pr]] <- list(os = prob_tab(Mo, c("age", "lbili", "inr")), failure = prob_tab(Mf, c("age", "lbili", "inr")),
                    diag = list(os = Mo$diag[c("rhat_max", "ess_bulk_min", "divergences")], failure = Mf$diag[c("rhat_max", "ess_bulk_min", "divergences")]))
  RQ2D[[pr]] <- list(os = Mo$draws[, c("age", "lbili", "inr")], failure = Mf$draws[, c("age", "lbili", "inr")]) }
R$rq2 <- RQ2; saveRDS(RQ2D, "results/main/rq2_prior_draws.rds")
# ROPE sensitivity (vague prior, primary draws of 64_age_bili_inr.R)
AB <- readRDS("results/main/abi_draws.rds"); RO <- list(narrow = c(0.97, 1 / 0.97), primary = ROPE, wide = c(0.90, 1 / 0.90))
R$rope <- lapply(RO, function(r) lapply(AB, function(Dr) sapply(c("age", "lbili", "inr"), function(v) { tr <- exp(Dr[, v] * UNIT[[v]]); mean(tr > r[1] & tr < r[2]) })))
# ---------------- prior predictive check: implied median survival (months) of the development patients ----------------
Xo0 <- design(os, OS_SEL, SPEC$OS); Z <- sweep(sweep(Xo0, 2, colMeans(Xo0)), 2, apply(Xo0, 2, sd), "/"); K <- ncol(Z); n <- nrow(Z)
draw_beta <- function(p, nd) { if (p$prior == "normal") return(matrix(rnorm(nd * K, 0, p$sd_beta), nd))
  if (p$prior == "student") return(matrix(p$sd_beta * rt(nd * K, p$t_df), nd))
  tau0 <- p$hs_p0 / (K - p$hs_p0) / sqrt(n); tau <- abs(rcauchy(nd, 0, tau0)); c2 <- p$hs_slab_scale^2 / rgamma(nd, 2, 2)
  lam <- matrix(abs(rcauchy(nd * K)), nd); lt <- sqrt(c2 * lam^2 / (c2 + tau^2 * lam^2)); matrix(rnorm(nd * K), nd) * lt * tau }
med_gamma <- function(eta, s) qgamma(0.5, shape = 1 / s^2, scale = s^2 * exp(eta))
PPC <- list(); nd <- 4000
for (pr in names(PRI)) { B <- draw_beta(PRI[[pr]], nd)
  for (ip in c("vague_intercept", "centered_intercept")) {
    mu <- if (ip == "vague_intercept") rnorm(nd, 0, 10) else rnorm(nd, log(24), 1); ls <- if (ip == "vague_intercept") rnorm(nd, 0, 10) else rnorm(nd, log(0.7), 0.5)
    i <- sample(n, nd, TRUE); eta <- mu + rowSums(B * Z[i, ]); s <- pmin(exp(ls), 50); med <- suppressWarnings(med_gamma(eta, s))
    PPC[[pr]][[ip]] <- c(p_below_1m = mean(med < 1, na.rm = TRUE), p_above_20y = mean(med > 240, na.rm = TRUE), p_1m_20y = mean(med >= 1 & med <= 240, na.rm = TRUE),
      q05 = unname(quantile(med, .05, na.rm = TRUE)), q50 = unname(quantile(med, .5, na.rm = TRUE)), q95 = unname(quantile(med, .95, na.rm = TRUE)),
      lp_sd_q50 = unname(median(apply(B[1:500, ] %*% t(Z), 1, sd)))) } }
R$prior_predictive <- PPC
# ---------------- figure: time ratios of the overall-survival and failure models under the six priors ----------------
cols <- c(vague = "#1f4e79", normal1 = "#4f8fc0", student = "#2a9d8f", horseshoe = "#c0504d", hs_sparse = "#e07a5f", hs_slab1 = "#e9a23b")
lab <- c(afp_fp1 = "AFP^-1/2 term", afp_fp2 = "log AFP term", alb = "Albumin", lbili = "log bilirubin", lcr = "log creatinine", hgb = "Hemoglobin", size = "Tumor size",
  smoking = "Smoking", multi = "Multiple tumors", varices = "Varices", dm = "Diabetes", age = "Age", plt = "Platelets")
cairo_pdf("results/main/fig/prior_sensitivity.pdf", width = 10, height = 4.6); par(mfrow = c(1, 2), mar = c(4, 8.5, 2.2, 1), cex = .78)
for (m in c("OS", "F")) { T <- R$tr[[m]]; trm <- setdiff(T$vague$term, "afp_fp1"); k <- length(trm); y0 <- k:1
  xr <- range(unlist(lapply(T, function(z) c(z$lo[z$term %in% trm], z$hi[z$term %in% trm]))))
  plot(NA, xlim = xr, ylim = c(.5, k + .5), log = "x", yaxt = "n", ylab = "", xlab = "Time ratio per unit (95% credible interval)"); abline(v = 1, lty = 3)
  axis(2, at = y0, labels = lab[trm], las = 1, cex.axis = .85); off <- seq(.3, -.3, length.out = length(cols))
  for (j in seq_along(cols)) { z <- T[[names(cols)[j]]]; z <- z[match(trm, z$term), ]; segments(z$lo, y0 + off[j], z$hi, y0 + off[j], col = cols[j]); points(z$TR_median, y0 + off[j], pch = 16, cex = .55, col = cols[j]) }
  legend(if (m == "F") "topleft" else "bottomright", c("Vague N(0,100)", "N(0,1)", "Student-t(3,0,0.5)", "Horseshoe p0=3", "Horseshoe p0=1", "Horseshoe p0=6, s=1"), col = cols, pch = 16, lty = 1, bty = "n", cex = .65)
  title(c(OS = "(a) Overall survival", F = "(b) TACE failure (cause-specific)")[m], adj = 0, cex.main = 1) }
dev.off()
write_json(R, "results/main/prior_sensitivity.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("69 done\n"); str(R$validation); str(R$rq2, max.level = 2); print(R$prior_predictive)
