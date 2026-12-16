# 65_uncertainty.R : individual posterior predictive distributions (Collett Section 16.7). For each validation patient, the
# posterior mean and 95% credible interval of 24-month survival and of the 24-month cumulative incidence of TACE failure, and the
# posterior probability that the patient's risk exceeds a clinical threshold.
source("R/utils_bayes.R"); D <- readRDS("data/_bayes_data.rds"); FITS <- readRDS("results/main/fits.rds"); U <- list()
PR <- Sys.getenv("MAIN_PRIOR", "vague"); U$prior <- PR
classify <- function(p) table(factor(ifelse(p >= 0.9, "confident_above", ifelse(p <= 0.1, "confident_below", "uncertain")), c("confident_below", "uncertain", "confident_above")))
# ---- overall survival: probability that 2-year survival is below 50% (median survival under 2 years) ----
val <- D$os_val; Xv <- design(val, OS_SEL, SPEC$OS); A <- surv_draws(FITS$OS[[PR]], Xv, c(12, 24)); s24 <- A[, , 2]
U$os <- list(width24 = as.list(unclass(summary(apply(s24, 2, quantile, .975) - apply(s24, 2, quantile, .025)))))
p50 <- colMeans(s24 < 0.5); U$os$class <- as.list(unclass(classify(p50))); U$os$point_below50 <- sum(colMeans(s24) < 0.5)
# ---- TACE failure: probability that the 24-month risk of failure exceeds 40% ----
cv <- D$cr_val; XF <- design(cv, F_SEL, SPEC$F); XD <- design(cv, D_SEL, SPEC$D); C <- cif_draws(FITS$F[[PR]], FITS$D[[PR]], XF, XD, c(12, 24)); f24 <- C[, , 2]
U$cr <- list(width24 = as.list(unclass(summary(apply(f24, 2, quantile, .975) - apply(f24, 2, quantile, .025)))))
p40 <- colMeans(f24 > 0.4); U$cr$class <- as.list(unclass(classify(p40))); U$cr$point_above40 <- sum(colMeans(f24) > 0.4)
# observed outcome by certainty class (Aalen-Johansen 24-month incidence of failure; Kaplan-Meier 24-month mortality)
cls_f <- ifelse(p40 >= 0.9, "confident_above", ifelse(p40 <= 0.1, "confident_below", "uncertain"))
U$cr$obs_by_class <- sapply(c("confident_below", "uncertain", "confident_above"), function(k) if (sum(cls_f == k) >= 10) aj_cif(cv[cls_f == k, ], 24) else NA)
cls_o <- ifelse(p50 >= 0.9, "confident_above", ifelse(p50 <= 0.1, "confident_below", "uncertain")); dd <- data.frame(time = val$time, status = val$status)
U$os$obs_by_class <- sapply(c("confident_below", "uncertain", "confident_above"), function(k) if (sum(cls_o == k) >= 10) km_risk(dd[cls_o == k, ], 24) else NA)
# ---- example patients in the development cohort (10th, 50th and 90th centile of predicted risk) with 95% credible bands ----
tg <- seq(1, 48, 1); dv <- D$os_dev; Xd <- design(dv, OS_SEL, SPEC$OS); m24 <- colMeans(surv_draws(FITS$OS[[PR]], Xd, 24, 400)[, , 1])
exo <- sapply(c(.9, .5, .1), function(q) which.min(abs(m24 - quantile(m24, q)))); So <- post_summ(surv_draws(FITS$OS[[PR]], Xd[exo, , drop = FALSE], tg))
cd <- D$cr_dev; XFd <- design(cd, F_SEL, SPEC$F); XDd <- design(cd, D_SEL, SPEC$D); f24d <- colMeans(cif_draws(FITS$F[[PR]], FITS$D[[PR]], XFd, XDd, 24, 300)[, , 1])
exf <- sapply(c(.1, .5, .9), function(q) which.min(abs(f24d - quantile(f24d, q)))); Fo <- post_summ(cif_draws(FITS$F[[PR]], FITS$D[[PR]], XFd[exf, , drop = FALSE], XDd[exf, , drop = FALSE], tg))
U$examples <- list(os_s24 = So$mean[, 24], os_s24_lo = So$lo[, 24], os_s24_hi = So$hi[, 24], f24 = Fo$mean[, 24], f24_lo = Fo$lo[, 24], f24_hi = Fo$hi[, 24])
cl <- c("#1f4e79", "grey40", "#c0504d")
cairo_pdf("results/main/fig/uncertainty.pdf", width = 10, height = 3.4); par(mfrow = c(1, 3), mar = c(4, 4.2, 2.2, 1), cex = .8)
plot(NA, xlim = c(0, 48), ylim = c(0, 1), xlab = "Months since first TACE", ylab = "Survival probability")
for (j in 1:3) { polygon(c(tg, rev(tg)), c(So$lo[j, ], rev(So$hi[j, ])), col = adjustcolor(cl[j], .2), border = NA); lines(tg, So$mean[j, ], col = cl[j], lwd = 2) }
legend("bottomleft", c("Low risk", "Median risk", "High risk"), col = cl, lwd = 2, bty = "n", cex = .75); title("(a) Overall survival, 95% credible bands", adj = 0, cex.main = 1)
plot(NA, xlim = c(0, 48), ylim = c(0, 1), xlab = "Months since first TACE", ylab = "Cumulative incidence of failure")
for (j in 1:3) { polygon(c(tg, rev(tg)), c(Fo$lo[j, ], rev(Fo$hi[j, ])), col = adjustcolor(cl[j], .2), border = NA); lines(tg, Fo$mean[j, ], col = cl[j], lwd = 2) }
title("(b) TACE failure, 95% credible bands", adj = 0, cex.main = 1)
o <- order(colMeans(f24)); m <- colMeans(f24)[o]; lo <- apply(f24, 2, quantile, .025)[o]; hi <- apply(f24, 2, quantile, .975)[o]; x <- seq_along(o)
col <- ifelse(lo > 0.4, "#c0504d", ifelse(hi < 0.4, "#1f4e79", "grey60"))
plot(x, m, pch = 16, cex = .35, ylim = c(0, 1), xlab = "Validation patients, ordered by predicted risk", ylab = "24-month risk of failure", col = col); segments(x, lo, x, hi, col = adjustcolor(col, .5)); abline(h = .4, lty = 2)
title("(c) Individual risks and 95% intervals", adj = 0, cex.main = 1); dev.off()
write_json(U, "results/main/uncertainty.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("65 done\n"); str(U)
