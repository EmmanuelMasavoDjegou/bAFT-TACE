# 63_validation.R : does Bayesian estimation improve prediction in later patients? Temporal validation (2021-2023) of the
# maximum likelihood (ML), vague-prior and horseshoe-prior versions of the overall-survival and TACE-failure models.
source("R/utils_bayes.R"); set.seed(63)
D <- readRDS("data/_bayes_data.rds"); FITS <- readRDS("results/main/fits.rds"); V <- list(); P3 <- c("ML", "vague", "horseshoe")
# ---------------- overall survival ----------------
val <- D$os_val; Xv <- design(val, OS_SEL, SPEC$OS); grid <- 1:48; dd <- data.frame(time = val$time, status = val$status)
S <- list(ML = FITS$OS$ML$S(Xv, grid)); for (pr in c("vague", "horseshoe")) S[[pr]] <- post_summ(surv_draws(FITS$OS[[pr]], Xv, grid))$mean
os_metrics <- function(Sm) c(C24 = cindex(Sm, dd, 24), IBS = mean(ibs_contrib(Sm, dd)), OE12 = oe_ratio(Sm, dd, 12), OE24 = oe_ratio(Sm, dd, 24), OE36 = oe_ratio(Sm, dd, 36),
  SL12 = cal_slope(Sm, dd, 12), SL24 = cal_slope(Sm, dd, 24), SL36 = cal_slope(Sm, dd, 36))
V$os <- t(sapply(S, os_metrics))
sc <- Score(lapply(S, function(Sm) 1 - Sm[, c(12, 24, 36)]), formula = Surv(time, status) ~ 1, data = dd, times = c(12, 24, 36), metrics = c("auc", "brier"),
  summary = "ipa", null.model = TRUE, conf.int = TRUE, contrasts = TRUE, cens.model = "km")
V$os_auc <- as.data.frame(sc$AUC$score); V$os_brier <- as.data.frame(sc$Brier$score); V$os_auc_c <- as.data.frame(sc$AUC$contrasts); V$os_brier_c <- as.data.frame(sc$Brier$contrasts)
# paired bootstrap of differences in C and IBS against ML (2,000 resamples of validation patients)
B <- 2000; dC <- dI <- matrix(NA, B, 2, dimnames = list(NULL, c("vague", "horseshoe"))); ib <- lapply(S, function(Sm) ibs_contrib(Sm, dd))
for (b in 1:B) { i <- sample(nrow(dd), replace = TRUE); db <- dd[i, ]; c0 <- cindex(S$ML[i, ], db, 24)
  for (pr in c("vague", "horseshoe")) { dC[b, pr] <- cindex(S[[pr]][i, ], db, 24) - c0; dI[b, pr] <- mean(ib[[pr]][i]) - mean(ib$ML[i]) } }
V$os_diff <- lapply(c(vague = "vague", horseshoe = "horseshoe"), function(pr) list(dC = c(V$os[pr, "C24"] - V$os["ML", "C24"], quantile(dC[, pr], c(.025, .975))),
  dIBS = c(V$os[pr, "IBS"] - V$os["ML", "IBS"], quantile(dI[, pr], c(.025, .975)))))
V$os_maxabs_diff_S24 <- sapply(c("vague", "horseshoe"), function(pr) max(abs(S[[pr]][, 24] - S$ML[, 24])))

# ---------------- TACE failure (competing risks) ----------------
cv <- D$cr_val; XF <- design(cv, F_SEL, SPEC$F); XD <- design(cv, D_SEL, SPEC$D)
Fc <- list(ML = ml_cif(FITS$F$ML, FITS$D$ML, XF, XD, HOR))
for (pr in c("vague", "horseshoe")) Fc[[pr]] <- post_summ(cif_draws(FITS$F[[pr]], FITS$D[[pr]], XF, XD, HOR))$mean
scr <- score_cr(Fc, cv, HOR, contrasts = TRUE)
V$cr_auc <- as.data.frame(scr$AUC$score); V$cr_brier <- as.data.frame(scr$Brier$score); V$cr_auc_c <- as.data.frame(scr$AUC$contrasts); V$cr_brier_c <- as.data.frame(scr$Brier$contrasts)
V$cr_oe <- sapply(Fc, function(F) sapply(seq_along(HOR), function(j) aj_cif(cv, HOR[j]) / mean(F[, j])))
V$cr_slope <- sapply(Fc, function(F) sapply(seq_along(HOR), function(j) cal_slope_cr(F[, j], cv, HOR[j])))
V$cr_maxabs_diff_F24 <- sapply(c("vague", "horseshoe"), function(pr) max(abs(Fc[[pr]][, 2] - Fc$ML[, 2])))
# spread of predictions: SD of predicted 24-month risk (shrinkage narrows it)
V$spread <- list(os_sd_risk24 = sapply(S, function(Sm) sd(1 - Sm[, 24])), cr_sd_F24 = sapply(Fc, function(F) sd(F[, 2])))
saveRDS(list(S = S, Fc = Fc), "results/main/val_preds.rds")

# ---------------- figure: time ratios under ML, vague and horseshoe priors ----------------
FR <- fromJSON("results/main/fits.json")
cairo_pdf("results/main/fig/coef_compare.pdf", width = 10, height = 4.2); par(mfrow = c(1, 2), mar = c(4, 8.5, 2.2, 1), cex = .8)
lab <- c(afp_fp1 = "AFP^-1/2 term", afp_fp2 = "log AFP term", alb = "Albumin", lbili = "log bilirubin", lcr = "log creatinine", hgb = "Hemoglobin", size = "Tumor size",
  smoking = "Smoking", multi = "Multiple tumors", varices = "Varices", dm = "Diabetes", age = "Age", plt = "Platelets")
for (m in c("OS", "F")) { cf <- FR[[m]]$coef; cf <- cf[!cf$term %in% c("(Intercept)", "log_sigma", "afp_fp1"), ]; k <- nrow(cf)
  xr <- range(exp(c(cf$ML - 2 * cf$ML_se, cf$ML + 2 * cf$ML_se, cf$horseshoe_lo, cf$horseshoe_hi)))
  plot(NA, xlim = xr, ylim = c(.5, k + .5), log = "x", yaxt = "n", ylab = "", xlab = "Time ratio (95% interval)"); abline(v = 1, lty = 3)
  axis(2, at = k:1, labels = lab[cf$term], las = 1, cex.axis = .85)
  y <- k:1; segments(exp(cf$ML - 1.96 * cf$ML_se), y + .2, exp(cf$ML + 1.96 * cf$ML_se), y + .2, col = "grey40"); points(exp(cf$ML), y + .2, pch = 16, col = "grey40")
  segments(exp(cf$vague_lo), y, exp(cf$vague_hi), y, col = "#1f4e79"); points(exp(cf$vague_median), y, pch = 15, col = "#1f4e79")
  segments(exp(cf$horseshoe_lo), y - .2, exp(cf$horseshoe_hi), y - .2, col = "#c0504d"); points(exp(cf$horseshoe_median), y - .2, pch = 17, col = "#c0504d")
  legend(if (m == "F") "topleft" else "bottomright", c("Maximum likelihood", "Bayes, vague prior", "Bayes, horseshoe prior"), col = c("grey40", "#1f4e79", "#c0504d"), pch = c(16, 15, 17), lty = 1, bty = "n", cex = .75)
  title(c(OS = "(a) Overall survival (gamma AFT)", F = "(b) TACE failure (log-logistic AFT)")[m], adj = 0, cex.main = 1) }
dev.off()
write_json(V, "results/main/validation.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("63 done\n"); print(round(V$os, 4)); str(V$os_diff); print(V$os_auc, digits = 3); print(V$os_brier, digits = 3); print(V$cr_auc, digits = 3); print(V$cr_brier, digits = 3); print(V$cr_oe); print(V$cr_slope)
print(V$cr_brier_c, digits = 3); print(V$spread); print(V$os_maxabs_diff_S24); print(V$cr_maxabs_diff_F24)
