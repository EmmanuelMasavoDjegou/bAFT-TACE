# 71_updating_sensitivity.R : exploratory sensitivity analyses of the updating results of 66_updating.R (primary analysis).
#   (a) Sampling variability of recalibration: update samples of n = 25, 50, 75, 100, 125 drawn at random (25 replicates) from
#       the 150 earliest validation patients; fixed test set as in 66 (patients after the first 150 by date).
#   (b) Ordering: the 381 validation patients in random order (25 permutations); first 100 used for recalibration, the other
#       281 for testing. This removes calendar time from the split.
#   (c) Alternative temporal partitions: test set = patients after the first 100, 150 or 200 by date; recalibration on those earlier patients.
#   (d) Calendar drift: observed and predicted (development posterior, vague prior) 12-month mortality and failure by period of first TACE.
#   (e) Discounted (power-type) prior for the full update: development posterior covariance divided by a0 = 0.5, 0.2, 0.1.
#   (f) Bootstrap 95% intervals (test patients resampled, predictions fixed) for the test-set O/E of the primary strategies.
source("R/utils_ext.R"); suppressMessages(library(prodlim)); set.seed(71)
D <- readRDS("data/_bayes_data.rds"); FITS <- readRDS("results/main/fits.rds"); PR <- "vague"
MCR <- list(chains = 2, warmup = 500, iter = 1500, seed = 71); MCF <- list(chains = 4, warmup = 500, iter = 1500, seed = 66); NREP <- 25
val <- D$os_val[order(D$os_val$tace_date), ]; Xv <- design(val, OS_SEL, SPEC$OS)
cv <- D$cr_val[order(D$cr_val$tace_date), ]; XF <- design(cv, F_SEL, SPEC$F); XD <- design(cv, D_SEL, SPEC$D)
stopifnot(identical(val$id, cv$id)); e1 <- as.integer(cv$cause == 1); e2 <- as.integer(cv$cause == 2)
M0 <- list(OS = FITS$OS[[PR]], F = FITS$F[[PR]], D = FITS$D[[PR]])
lpv <- list(OS = as.numeric(Xv %*% colMeans(M0$OS$draws)[colnames(Xv)]), F = as.numeric(XF %*% colMeans(M0$F$draws)[colnames(XF)]),
            D = as.numeric(XD %*% colMeans(M0$D$draws)[colnames(XD)]))
recal <- function(m, idx) { M <- M0[[m]]; Dd <- M$draws; tt <- if (m == "OS") val$time else cv$ctime; ev <- switch(m, OS = val$status, F = e1, D = e2)
  fit_ext(tt[idx], ev[idx], matrix(0, length(idx), 0), M$fam, "normal", offset = lpv[[m]][idx], mu_prior = c(mean(Dd[, 1]), 1),
          ls_prior = c(mean(Dd[, ncol(Dd)]), 0.5), mcmc = MCR, loo = FALSE, init_at_prior = TRUE) }
S_recal <- function(Mr, test) apply(surv_draws(Mr, matrix(0, length(test), 0), 1:36, 500, lpv$OS[test]), c(2, 3), mean)
F_recal <- function(MrF, MrD, test) apply(cif_draws(MrF, MrD, matrix(0, length(test), 0), matrix(0, length(test), 0), c(12, 24), 300,
  offF = lpv$F[test], offD = lpv$D[test]), c(2, 3), mean)
osm <- function(S, test) { dd <- data.frame(time = val$time[test], status = val$status[test]); c(OE12 = oe_ratio(S, dd, 12), OE24 = oe_ratio(S, dd, 24), SL24 = cal_slope(S, dd, 24)) }
crm <- function(Fm, test) { ct <- cv[test, ]; c(OE12 = aj_cif(ct, 12) / mean(Fm[, 1]), OE24 = aj_cif(ct, 24) / mean(Fm[, 2]), SL24 = cal_slope_cr(Fm[, 2], ct, 24)) }
one_recal <- function(upd_idx, test) { Mo <- recal("OS", upd_idx); MF <- recal("F", upd_idx); MDd <- recal("D", upd_idx)
  c(os = osm(S_recal(Mo, test), test), cr = crm(F_recal(MF, MDd, test), test),
    os_shift = mean(Mo$draws[, 1]) - mean(M0$OS$draws[, 1]), f_shift = mean(MF$draws[, 1]) - mean(M0$F$draws[, 1]),
    rhat = max(Mo$diag$rhat_max, MF$diag$rhat_max, MDd$diag$rhat_max), div = Mo$diag$divergences + MF$diag$divergences + MDd$diag$divergences) }
R <- list(); test0 <- 151:nrow(val)
# all random update samples and permutations are drawn here, before any call to cif_draws() (which calls set.seed(7) and
# would otherwise make every replicate identical)
NA_ <- c(25, 50, 75, 100, 125); IDX_A <- lapply(NA_, function(n) lapply(seq_len(NREP), function(r) sort(sample(150, n)))); names(IDX_A) <- NA_
PERM_B <- lapply(seq_len(NREP), function(r) sample(nrow(val)))
ONLY_AB <- Sys.getenv("ONLY_AB") == "1"
if (ONLY_AB) R <- fromJSON("results/main/updating_sensitivity.json", simplifyVector = TRUE)
Fz_S <- apply(surv_draws(M0$OS, Xv, 1:36, 500), c(2, 3), mean); Fz_F <- apply(cif_draws(M0$F, M0$D, XF, XD, c(12, 24), 300), c(2, 3), mean)
# ---------------- (a) random update samples from the 150 earliest patients ----------------
A <- NULL; for (n in NA_) for (r in seq_len(NREP)) { cat("a", n, r, "\n"); idx <- IDX_A[[as.character(n)]][[r]]; A <- rbind(A, c(n = n, rep = r, one_recal(idx, test0))) }
A <- rbind(A, c(n = 150, rep = 1, one_recal(1:150, test0))); R$a_raw <- as.data.frame(A)
R$a_summary <- do.call(rbind, lapply(split(R$a_raw, R$a_raw$n), function(z) data.frame(n = z$n[1], reps = nrow(z),
  os_OE24_med = median(z$os.OE24), os_OE24_q10 = quantile(z$os.OE24, .1), os_OE24_q90 = quantile(z$os.OE24, .9), os_OE24_within10 = mean(abs(z$os.OE24 - 1) <= 0.1),
  cr_OE24_med = median(z$cr.OE24), cr_OE24_q10 = quantile(z$cr.OE24, .1), cr_OE24_q90 = quantile(z$cr.OE24, .9), cr_OE24_within10 = mean(abs(z$cr.OE24 - 1) <= 0.1), row.names = NULL)))
# ---------------- (b) random ordering of all validation patients ----------------
B <- NULL; for (r in seq_len(NREP)) { cat("b", r, "\n"); p <- PERM_B[[r]]; tst <- sort(p[-(1:100)]); B <- rbind(B, c(rep = r, one_recal(sort(p[1:100]), tst), frozen_os = osm(Fz_S[tst, ], tst), frozen_cr = crm(Fz_F[tst, ], tst))) }
R$b_raw <- as.data.frame(B)
R$b_summary <- c(os_OE24_med = median(R$b_raw$os.OE24), os_OE24_q10 = unname(quantile(R$b_raw$os.OE24, .1)), os_OE24_q90 = unname(quantile(R$b_raw$os.OE24, .9)),
  cr_OE24_med = median(R$b_raw$cr.OE24), cr_OE24_q10 = unname(quantile(R$b_raw$cr.OE24, .1)), cr_OE24_q90 = unname(quantile(R$b_raw$cr.OE24, .9)),
  frozen_os_OE24_med = median(R$b_raw$frozen_os.OE24), frozen_cr_OE24_med = median(R$b_raw$frozen_cr.OE24))
if (!ONLY_AB) {
# ---------------- (c) alternative temporal partitions ----------------
C <- NULL; for (cut in c(100, 150, 200)) { cat("c", cut, "\n"); test <- (cut + 1):nrow(val)
  C <- rbind(C, c(cut = cut, n_test = length(test), test_from = as.numeric(val$tace_date[cut + 1]), frozen_os = osm(Fz_S[test, ], test), frozen_cr = crm(Fz_F[test, ], test), recal = one_recal(1:cut, test))) }
R$c <- as.data.frame(C); R$c$test_from <- as.character(as.Date(R$c$test_from, origin = "1970-01-01"))
# ---------------- (d) calendar drift (all 994 patients, development posterior) ----------------
osa <- rbind(D$os_dev, D$os_val); cra <- rbind(D$cr_dev, D$cr_val); stopifnot(identical(osa$id, cra$id))
Sa <- apply(surv_draws(M0$OS, design(osa, OS_SEL, SPEC$OS), 12, 500), c(2, 3), mean)[, 1]
Fa <- apply(cif_draws(M0$F, M0$D, design(cra, F_SEL, SPEC$F), design(cra, D_SEL, SPEC$D), 12, 300), c(2, 3), mean)[, 1]
yr <- as.numeric(format(osa$tace_date, "%Y")); per <- cut(yr, c(2013, 2016, 2018, 2020, 2021, 2023), labels = c("2014-2016", "2017-2018", "2019-2020", "2021", "2022-2023"))
R$d <- do.call(rbind, lapply(levels(per), function(k) { i <- which(per == k); dd <- data.frame(time = osa$time[i], status = osa$status[i])
  o1 <- km_risk(dd, 12); f1 <- aj_cif(cra[i, ], 12); bo <- replicate(300, { j <- sample(i, replace = TRUE); km_risk(data.frame(time = osa$time[j], status = osa$status[j]), 12) / mean(1 - Sa[j]) })
  bf <- replicate(300, { j <- sample(i, replace = TRUE); aj_cif(cra[j, ], 12) / mean(Fa[j]) })
  data.frame(period = k, n = length(i), obs_mort12 = o1, pred_mort12 = mean(1 - Sa[i]), oe_mort12 = o1 / mean(1 - Sa[i]), oe_mort_lo = quantile(bo, .025), oe_mort_hi = quantile(bo, .975),
    obs_fail12 = f1, pred_fail12 = mean(Fa[i]), oe_fail12 = f1 / mean(Fa[i]), oe_fail_lo = quantile(bf, .025), oe_fail_hi = quantile(bf, .975), row.names = NULL) }))
# ---------------- (e) discounted prior for the full update ----------------
full_upd <- function(m, idx, a0) { M <- M0[[m]]; tt <- if (m == "OS") val$time else cv$ctime; ev <- switch(m, OS = val$status, F = e1, D = e2); X <- switch(m, OS = Xv, F = XF, D = XD)
  fit_ext(tt[idx], ev[idx], X[idx, , drop = FALSE], M$fam, "mvn", ctr = M$ctr, scl = M$scl, mvn = list(m = colMeans(M$zdraws), S = cov(M$zdraws) / a0), mcmc = MCF, loo = FALSE, init_at_prior = TRUE) }
E <- NULL; for (a0 in c(1, 0.5, 0.2, 0.1)) for (n in c(50, 100, 150)) { cat("e", a0, n, "\n"); idx <- 1:n
  Mo <- full_upd("OS", idx, a0); MF <- full_upd("F", idx, a0); MDd <- full_upd("D", idx, a0)
  S <- apply(surv_draws(Mo, Xv[test0, ], 1:36, 500), c(2, 3), mean); Fm <- apply(cif_draws(MF, MDd, XF[test0, ], XD[test0, ], c(12, 24), 300), c(2, 3), mean)
  dd <- data.frame(time = val$time[test0], status = val$status[test0])
  E <- rbind(E, c(a0 = a0, n = n, os = osm(S, test0), os_C24 = cindex(S, dd, 24), cr = crm(Fm, test0), rhat = max(Mo$diag$rhat_max, MF$diag$rhat_max, MDd$diag$rhat_max))) }
R$e <- as.data.frame(E)
# ---------------- (f) bootstrap intervals for the test-set O/E (frozen; recalibration with the first 100) ----------------
Mo <- recal("OS", 1:100); MF <- recal("F", 1:100); MDd <- recal("D", 1:100); Sr <- S_recal(Mo, test0); Fr <- F_recal(MF, MDd, test0)
bo <- function(S, Fm) t(replicate(500, { j <- sample(length(test0), replace = TRUE); tj <- test0[j]
  dd <- data.frame(time = val$time[tj], status = val$status[tj]); c(os_OE24 = km_risk(dd, 24) / mean(1 - S[j, 24]), cr_OE24 = aj_cif(cv[tj, ], 24) / mean(Fm[j, 2])) }))
R$f <- list(frozen = apply(bo(Fz_S[test0, ], Fz_F[test0, ]), 2, quantile, c(.025, .5, .975)), recal100 = apply(bo(Sr, Fr), 2, quantile, c(.025, .5, .975)))
}
cairo_pdf("results/main/fig/updating_sensitivity.pdf", width = 10, height = 3.4); par(mfrow = c(1, 3), mar = c(4, 4.2, 2.2, 1), cex = .8)
for (k in list(list("os.OE24", "O/E, 24-month mortality", "(a) Overall survival: recalibration"), list("cr.OE24", "O/E, 24-month failure", "(b) TACE failure: recalibration"))) {
  z <- R$a_raw; plot(jitter(z$n, .6), z[[k[[1]]]], pch = 16, cex = .5, col = adjustcolor("#1f4e79", .5), xlab = "Patients used for recalibration (random from earliest 150)", ylab = k[[2]],
    ylim = range(c(z[[k[[1]]]], 1)), xlim = c(15, 160)); abline(h = 1, lty = 3)
  s <- tapply(z[[k[[1]]]], z$n, median); lines(as.numeric(names(s)), s, lwd = 2, col = "#1f4e79"); title(k[[3]], adj = 0, cex.main = 1) }
d <- R$d; x <- seq_len(nrow(d)); plot(NA, xlim = c(.7, nrow(d) + .3), ylim = range(c(d$oe_mort_lo, d$oe_mort_hi, d$oe_fail_lo, d$oe_fail_hi, 1)), xaxt = "n", xlab = "Period of first TACE", ylab = "Observed / expected at 12 months")
axis(1, at = x, labels = d$period, cex.axis = .8); abline(h = 1, lty = 3); abline(v = 3.5, lty = 2, col = "grey60")
segments(x - .08, d$oe_mort_lo, x - .08, d$oe_mort_hi, col = "#1f4e79"); points(x - .08, d$oe_mort12, pch = 16, col = "#1f4e79")
segments(x + .08, d$oe_fail_lo, x + .08, d$oe_fail_hi, col = "#c0504d"); points(x + .08, d$oe_fail12, pch = 17, col = "#c0504d")
legend("topleft", c("Mortality", "TACE failure"), col = c("#1f4e79", "#c0504d"), pch = c(16, 17), bty = "n", cex = .75); title("(c) Calendar drift (development posterior)", adj = 0, cex.main = 1)
dev.off()
R$rhat_max <- max(c(R$a_raw$rhat, R$b_raw$rhat, R$c$recal.rhat, R$c[["recal.rhat"]], R$e$rhat), na.rm = TRUE); R$div_total <- sum(c(R$a_raw$div, R$b_raw$div, R$c$recal.div), na.rm = TRUE)
write_json(R, "results/main/updating_sensitivity.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("71 done\n"); print(R$a_summary, digits = 3); print(R$b_summary, digits = 3); print(R$c, digits = 3); print(R$d, digits = 3); print(R$e, digits = 3); print(R$f, digits = 3)
