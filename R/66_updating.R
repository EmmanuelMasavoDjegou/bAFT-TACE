# 66_updating.R : Bayesian updating with new patients. The validation cohort is ordered by date of first TACE; the first n patients
# (n = 25, 50, 100, 150) are used to update the models and the patients treated after the first 150 form a fixed test set.
#   frozen      : no updating; the development posterior is used as it is (label kept for the saved results)
#   recalibrate : linear predictor fixed at the development posterior mean; intercept and log sigma re-estimated with priors centered
#                 on their development values (normal, SD 1 and 0.5)
#   full        : all parameters updated, with the development posterior (multivariate normal approximation) as the prior
source("R/utils_bayes.R"); set.seed(66)
D <- readRDS("data/_bayes_data.rds"); FITS <- readRDS("results/main/fits.rds"); PR <- Sys.getenv("MAIN_PRIOR", "vague")
MC <- list(chains = 4, warmup = 500, iter = 1500, seed = 66); NS <- c(25, 50, 100, 150); DIAG <- list()
upd <- function(M0, time, ev, X, n_idx, how) {
  if (how == "frozen") return(M0)
  lp <- as.numeric(X %*% colMeans(M0$draws)[colnames(X)]); D0 <- M0$draws
  if (how == "recalibrate") { M <- fit_bayes(time[n_idx], ev[n_idx], X[n_idx, , drop = FALSE][, 0, drop = FALSE], M0$fam, "vague", offset = lp[n_idx],
      mu_prior = c(mean(D0[, 1]), 1), ls_prior = c(mean(D0[, ncol(D0)]), 0.5), mcmc = MC, init_at_prior = TRUE)
    M$lp_coef <- colMeans(D0)[colnames(X)]; M$type <- "recal"; return(M) }
  zm <- colMeans(M0$zdraws); zS <- cov(M0$zdraws)
  M <- fit_bayes(time[n_idx], ev[n_idx], X[n_idx, , drop = FALSE], M0$fam, "mvn", ctr = M0$ctr, scl = M0$scl, mvn = list(m = zm, S = zS), mcmc = MC, init_at_prior = TRUE); M }
surv_any <- function(M, X, grid) { if (!is.null(M$type) && M$type == "recal") { off <- as.numeric(X %*% M$lp_coef); return(post_summ(surv_draws(M, X[, 0, drop = FALSE], grid, 1000, off))$mean) }
  post_summ(surv_draws(M, X, grid))$mean }
cif_any <- function(MF, MD, XF, XD, grid) { rf <- !is.null(MF$type) && MF$type == "recal"; rd <- !is.null(MD$type) && MD$type == "recal"
  post_summ(cif_draws(MF, MD, if (rf) XF[, 0, drop = FALSE] else XF, if (rd) XD[, 0, drop = FALSE] else XD, grid, 1000,
    offF = if (rf) as.numeric(XF %*% MF$lp_coef) else NULL, offD = if (rd) as.numeric(XD %*% MD$lp_coef) else NULL))$mean }
# ---------------- overall survival ----------------
val <- D$os_val[order(D$os_val$tace_date), ]; Xv <- design(val, OS_SEL, SPEC$OS); test <- 151:nrow(val); dd <- data.frame(time = val$time[test], status = val$status[test])
R <- list(n_test = length(test), test_from = as.character(min(val$tace_date[test])), update_to = as.character(val$tace_date[NS])); OS <- list()
for (how in c("frozen", "recalibrate", "full")) for (n in (if (how == "frozen") 0 else NS)) { cat("OS", how, n, "\n")
  M <- upd(FITS$OS[[PR]], val$time, val$status, Xv, seq_len(n), how); S <- surv_any(M, Xv[test, , drop = FALSE], 1:36)
  if (how != "frozen") DIAG[[paste("OS", how, n)]] <- M$diag[c("rhat_max", "ess_min", "divergences")]
  OS[[paste(how, n)]] <- c(n = n, OE12 = oe_ratio(S, dd, 12), OE24 = oe_ratio(S, dd, 24), SL24 = cal_slope(S, dd, 24), C24 = cindex(S, dd, 24), IBS = mean(ibs_contrib(S, dd, 3:24))) }
R$os <- do.call(rbind, lapply(names(OS), function(k) data.frame(strategy = sub(" .*", "", k), t(OS[[k]]))))
# ---------------- TACE failure ----------------
cv <- D$cr_val[order(D$cr_val$tace_date), ]; XF <- design(cv, F_SEL, SPEC$F); XD <- design(cv, D_SEL, SPEC$D); tst <- 151:nrow(cv); ct <- cv[tst, ]
e1 <- as.integer(cv$cause == 1); e2 <- as.integer(cv$cause == 2); CR <- list()
for (how in c("frozen", "recalibrate", "full")) for (n in (if (how == "frozen") 0 else NS)) { cat("CR", how, n, "\n")
  MF <- upd(FITS$F[[PR]], cv$ctime, e1, XF, seq_len(n), how); MD <- upd(FITS$D[[PR]], cv$ctime, e2, XD, seq_len(n), how)
  if (how != "frozen") { DIAG[[paste("F", how, n)]] <- MF$diag[c("rhat_max", "ess_min", "divergences")]; DIAG[[paste("D", how, n)]] <- MD$diag[c("rhat_max", "ess_min", "divergences")] }
  F <- cif_any(MF, MD, XF[tst, , drop = FALSE], XD[tst, , drop = FALSE], HOR); q <- quick_perf(F[, 2, drop = FALSE], ct, 24)
  CR[[paste(how, n)]] <- c(n = n, OE12 = aj_cif(ct, 12) / mean(F[, 1]), OE24 = aj_cif(ct, 24) / mean(F[, 2]), SL24 = cal_slope_cr(F[, 2], ct, 24), AUC24 = unname(q["AUC"]), Brier24 = unname(q["Brier"]), IPA24 = unname(q["IPA"])) }
R$cr <- do.call(rbind, lapply(names(CR), function(k) data.frame(strategy = sub(" .*", "", k), t(CR[[k]]))))
cairo_pdf("results/main/fig/updating.pdf", width = 10, height = 3.4); par(mfrow = c(1, 3), mar = c(4, 4.2, 2.2, 1), cex = .8)
cl <- c(recalibrate = "#1f4e79", full = "#c0504d")
for (k in list(list("os", "OE24", "O/E, 24-month mortality", "(a) Overall survival: calibration"), list("cr", "OE24", "O/E, 24-month failure", "(b) TACE failure: calibration"),
               list("os", "IBS", "Integrated Brier score (3-24 months)", "(c) Overall survival: accuracy"))) {
  T <- R[[k[[1]]]]; fz <- T[T$strategy == "frozen", k[[2]]]; yl <- range(c(T[[k[[2]]]], if (k[[2]] == "OE24") 1))
  plot(NA, xlim = c(0, 160), ylim = yl, xlab = "New patients used for updating", ylab = k[[3]]); abline(h = fz, lty = 2, col = "grey40"); if (k[[2]] == "OE24") abline(h = 1, lty = 3)
  for (s in names(cl)) { z <- T[T$strategy == s, ]; lines(c(0, z$n), c(fz, z[[k[[2]]]]), type = "b", pch = 16, col = cl[s], lwd = 1.6) }
  legend("topright", c("No updating", "Recalibration", "Full Bayesian update"), col = c("grey40", cl), lty = c(2, 1, 1), pch = c(NA, 16, 16), bty = "n", cex = .75); title(k[[4]], adj = 0, cex.main = 1) }
dev.off()
R$diag <- DIAG; R$diag_rhat_max <- max(sapply(DIAG, `[[`, "rhat_max")); R$diag_ess_min <- min(sapply(DIAG, `[[`, "ess_min")); R$diag_div <- sum(sapply(DIAG, `[[`, "divergences"))
write_json(R, "results/main/updating.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("66 done\n"); print(R$os, digits = 3); print(R$cr, digits = 3)
