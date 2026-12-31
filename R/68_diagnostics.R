# 68_diagnostics.R : MCMC diagnostics, posterior predictive checks and numerical checks of the cumulative incidence.
#   (1) The six primary fits (3 models x vague/horseshoe) are re-run with the same seed and compared draw-for-draw with
#       results/main/fits.rds; rank-normalized R-hat, bulk/tail ESS, MCSE, divergences, tree-depth saturation and E-BFMI are reported.
#   (2) Posterior predictive checks in the development cohort: model-implied marginal survival (and cumulative incidence of
#       failure and of death without failure) with 95% posterior bands against Kaplan-Meier (Aalen-Johansen) estimates,
#       overall and within thirds of predicted risk. These are within-sample adequacy checks, not validation.
#   (3) Numerical integration of the cumulative incidence: step 0.25 vs 0.05 months; sensitivity to the random pairing of draws.
source("R/utils_ext.R"); suppressMessages(library(prodlim))
D <- readRDS("data/_bayes_data.rds"); FITS <- readRDS("results/main/fits.rds"); OUT <- list()
spec <- list(OS = list(data = D$os_dev, time = "time", ev = function(d) d$status, SEL = OS_SEL, spec = SPEC$OS, fam = "gamma"),
             F  = list(data = D$cr_dev, time = "ctime", ev = function(d) as.integer(d$cause == 1), SEL = F_SEL, spec = SPEC$F, fam = "loglogistic"),
             D  = list(data = D$cr_dev, time = "ctime", ev = function(d) as.integer(d$cause == 2), SEL = D_SEL, spec = SPEC$D, fam = "gamma"))
# ---------------- (1) MCMC diagnostics ----------------
DG <- list(); TR <- NULL
if (Sys.getenv("SKIP_MCMC") == "1") {           # re-use the diagnostics of an earlier run of this script (MCMC part unchanged)
  OLD <- fromJSON("results/main/diagnostics_mcmc.json", simplifyVector = TRUE); OUT$mcmc <- OLD$mcmc; OUT$mcmc_tables <- OLD$mcmc_tables
} else {
for (m in names(spec)) for (pr in c("vague", "horseshoe")) { s <- spec[[m]]; X <- design(s$data, s$SEL, s$spec); cat(m, pr, "\n")
  M <- fit_bayes(s$data[[s$time]], s$ev(s$data), X, s$fam, pr); dg <- mcmc_diag(M$fit, max_td = if (pr == "horseshoe") 14 else 12)
  dg$table$par <- c("mu", paste0("beta[", colnames(X), "]"), "log_sigma")
  if (m == "OS" && pr == "vague") { TR <- as.array(M$fit, pars = c("mu", "beta", "log_sigma")); saveRDS(TR, "results/main/trace_os_vague.rds") }
  DG[[paste(m, pr)]] <- dg; rm(M); gc() }
OUT$mcmc <- lapply(DG, function(z) z[c("rhat_max", "ess_bulk_min", "ess_tail_min", "mcse_ratio_max", "divergences", "treedepth_hits", "ebfmi_min", "n_draws", "chains")])
OUT$mcmc_tables <- lapply(DG, `[[`, "table")
write_json(OUT[c("mcmc", "mcmc_tables")], "results/main/diagnostics_mcmc.json", auto_unbox = TRUE, digits = 6, pretty = TRUE) }
# reproducibility: posterior SDs of the re-run (standardized scale) against the saved primary draws (draw order differs, so
# the comparison is distributional)
OUT$rerun_sd_ratio <- lapply(names(OUT$mcmc_tables), function(k) { mp <- strsplit(k, " ")[[1]]; z <- FITS[[mp[1]]][[mp[2]]]$zdraws
  tb <- OUT$mcmc_tables[[k]]; range(tb$sd / apply(z, 2, sd)) }); names(OUT$rerun_sd_ratio) <- names(OUT$mcmc_tables)
if (is.null(TR) && file.exists("results/main/trace_os_vague.rds")) TR <- readRDS("results/main/trace_os_vague.rds")
if (!is.null(TR)) {
# trace plots, overall-survival model, vague prior (chains overlaid)
nm <- dimnames(TR)[[3]]; sel <- c(1, 3, 4, 5, 13); lab <- c("Intercept (standardized)", "log AFP (FP2 term)", "Albumin", "log bilirubin", "log sigma")
cairo_pdf("results/main/fig/trace_os.pdf", width = 10, height = 5.2); par(mfrow = c(2, 3), mar = c(4, 4.2, 2.2, 1), cex = .75)
cl <- c("#1f4e79", "#c0504d", "#2a9d8f", "#e9a23b")
for (j in seq_along(sel)) { y <- TR[, , sel[j]]; plot(NA, xlim = c(1, nrow(y)), ylim = range(y), xlab = "Iteration after burn-in", ylab = lab[j])
  for (k in 1:ncol(y)) lines(y[, k], col = adjustcolor(cl[k], .45), lwd = .5); title(sprintf("(%s) %s", letters[j], lab[j]), adj = 0, cex.main = 1) }
rk <- apply(TR[, , sel[4]], c(1, 2), identity); r <- matrix(rank(rk), nrow(rk)); br <- seq(0, length(rk), length.out = 21)
plot(NA, xlim = c(0, length(rk)), ylim = c(0, 1.6 * nrow(rk) / 20), xlab = "Rank of draw (all chains)", ylab = "Count")
for (k in 1:ncol(r)) { h <- hist(r[, k], breaks = br, plot = FALSE); lines(h$mids, h$counts, type = "s", col = cl[k], lwd = 1.4) }
abline(h = nrow(rk) / 20, lty = 3); title("(f) Rank plot, log bilirubin", adj = 0, cex.main = 1); dev.off()

}
# ---------------- (2) posterior predictive checks (development cohort) ----------------
tg <- c(seq(1, 60, 1)); PR <- "vague"
km_at <- function(time, status, t) summary(survfit(Surv(time, status) ~ 1), times = t, extend = TRUE)$surv
os <- D$os_dev; Xo <- design(os, OS_SEL, SPEC$OS); A <- surv_draws(FITS$OS[[PR]], Xo, tg, 1000)
m24 <- colMeans(A[, , 24]); grp <- cut(m24, quantile(m24, c(0, 1/3, 2/3, 1)), include.lowest = TRUE, labels = c("high", "mid", "low"))
ppc_os <- function(idx) { marg <- apply(A[, idx, , drop = FALSE], c(1, 3), mean); km <- km_at(os$time[idx], os$status[idx], tg)
  list(km = km, mean = colMeans(marg), lo = apply(marg, 2, quantile, .025), hi = apply(marg, 2, quantile, .975)) }
P_os <- c(list(all = ppc_os(seq_len(nrow(os)))), lapply(split(seq_len(nrow(os)), grp), ppc_os))
cover <- function(P, at = c(6, 12, 24, 36, 48)) sapply(P, function(p) mean(p$km[at] >= p$lo[at] & p$km[at] <= p$hi[at]))
maxdiff <- function(P, at = c(6, 12, 24, 36, 48)) sapply(P, function(p) max(abs(p$km[at] - p$mean[at])))
OUT$ppc_os <- list(coverage = as.list(cover(P_os)), maxdiff = as.list(maxdiff(P_os)), at = c(6, 12, 24, 36, 48),
  table = lapply(P_os, function(p) data.frame(t = c(6, 12, 24, 36, 48), obs = p$km[c(6, 12, 24, 36, 48)], pred = p$mean[c(6, 12, 24, 36, 48)],
    lo = p$lo[c(6, 12, 24, 36, 48)], hi = p$hi[c(6, 12, 24, 36, 48)])))
# cumulative incidence of both causes from the two cause-specific posteriors
cif2_draws <- function(MF, MD, XF, XD, grid, ndraw = 500, step = 0.25, seed = 7) {
  u <- round(seq(step, max(grid), by = step), 8); S1 <- surv_draws(MF, XF, u, ndraw); set.seed(seed); S2 <- surv_draws(MD, XD, u, ndraw)
  S2 <- S2[sample(dim(S2)[1]), , , drop = FALSE]; nd <- min(dim(S1)[1], dim(S2)[1]); j <- match(round(grid, 8), u)
  F1 <- F2 <- SS <- array(NA, c(nd, nrow(XF), length(grid)))
  for (k in seq_len(nd)) { s1 <- matrix(S1[k, , ], nrow(XF)); s2 <- matrix(S2[k, , ], nrow(XF))
    F1[k, , ] <- cif_grid(s1, s2, 1)[, j, drop = FALSE]; F2[k, , ] <- cif_grid(s1, s2, 2)[, j, drop = FALSE]; SS[k, , ] <- (s1 * s2)[, j, drop = FALSE] }
  list(F1 = F1, F2 = F2, S = SS) }
cr <- D$cr_dev; XF <- design(cr, F_SEL, SPEC$F); XD <- design(cr, D_SEL, SPEC$D)
C <- cif2_draws(FITS$F[[PR]], FITS$D[[PR]], XF, XD, tg, 500)
f24 <- colMeans(C$F1[, , 24]); g2 <- cut(f24, quantile(f24, c(0, 1/3, 2/3, 1)), include.lowest = TRUE, labels = c("low", "mid", "high"))
aj_at <- function(df, t, k) { f <- prodlim(Hist(ctime, cause) ~ 1, data = df); predict(f, times = t, cause = k, type = "cuminc") }
ppc_cr <- function(idx, k) { A2 <- if (k == 1) C$F1 else C$F2; marg <- apply(A2[, idx, , drop = FALSE], c(1, 3), mean)
  list(km = as.numeric(aj_at(cr[idx, ], tg, k)), mean = colMeans(marg), lo = apply(marg, 2, quantile, .025), hi = apply(marg, 2, quantile, .975)) }
P_f <- c(list(all = ppc_cr(seq_len(nrow(cr)), 1)), lapply(split(seq_len(nrow(cr)), g2), ppc_cr, k = 1))
P_d <- c(list(all = ppc_cr(seq_len(nrow(cr)), 2)), lapply(split(seq_len(nrow(cr)), g2), ppc_cr, k = 2))
OUT$ppc_fail <- list(coverage = as.list(cover(P_f)), maxdiff = as.list(maxdiff(P_f)),
  table = lapply(P_f, function(p) data.frame(t = c(6, 12, 24, 36, 48), obs = p$km[c(6, 12, 24, 36, 48)], pred = p$mean[c(6, 12, 24, 36, 48)], lo = p$lo[c(6, 12, 24, 36, 48)], hi = p$hi[c(6, 12, 24, 36, 48)])))
OUT$ppc_death <- list(coverage = as.list(cover(P_d)), maxdiff = as.list(maxdiff(P_d)),
  table = lapply(P_d, function(p) data.frame(t = c(6, 12, 24, 36, 48), obs = p$km[c(6, 12, 24, 36, 48)], pred = p$mean[c(6, 12, 24, 36, 48)], lo = p$lo[c(6, 12, 24, 36, 48)], hi = p$hi[c(6, 12, 24, 36, 48)])))
cairo_pdf("results/main/fig/ppc.pdf", width = 10, height = 3.4); par(mfrow = c(1, 3), mar = c(4, 4.2, 2.2, 1), cex = .8)
gc3 <- c("#c0504d", "grey40", "#1f4e79")
pp <- function(P, ylab, main, ylim, labs) { plot(NA, xlim = c(0, 60), ylim = ylim, xlab = "Months since first TACE", ylab = ylab)
  for (j in 2:4) { p <- P[[j]]; polygon(c(tg, rev(tg)), c(p$lo, rev(p$hi)), col = adjustcolor(gc3[j - 1], .25), border = NA); lines(tg, p$mean, col = gc3[j - 1], lwd = 1.5)
    lines(tg, p$km, type = "s", lty = 2, col = gc3[j - 1]) }
  legend("topright", c(labs, "Model (95% band)", "Kaplan-Meier / Aalen-Johansen"), col = c(gc3, "black", "black"), lty = c(1, 1, 1, 1, 2), bty = "n", cex = .7)
  title(main, adj = 0, cex.main = 1) }
pp(P_os, "Survival probability", "(a) Overall survival", c(0, 1), c("Highest-risk third", "Middle third", "Lowest-risk third"))
pp(P_f, "Cumulative incidence of failure", "(b) TACE failure", c(0, .8), c("Lowest-risk third", "Middle third", "Highest-risk third"))
pp(P_d, "Cumulative incidence of death", "(c) Death without failure", c(0, .8), c("Lowest failure-risk third", "Middle third", "Highest failure-risk third"))
dev.off()
# ---------------- (3) numerical checks of the cumulative incidence (validation cohort, vague prior) ----------------
cv <- D$cr_val; XFv <- design(cv, F_SEL, SPEC$F); XDv <- design(cv, D_SEL, SPEC$D)
left_riemann <- function(MF, MD, XF, XD, grid, ndraw, step = 0.25) { u <- round(seq(step, max(grid), by = step), 8); S1 <- surv_draws(MF, XF, u, ndraw)
  set.seed(7); S2 <- surv_draws(MD, XD, u, ndraw); S2 <- S2[sample(dim(S2)[1]), , , drop = FALSE]; j <- match(round(grid, 8), u); out <- array(NA, c(dim(S1)[1], nrow(XF), length(grid)))
  for (k in seq_len(dim(S1)[1])) { s1 <- S1[k, , ]; S <- s1 * S2[k, , ]; Sm <- cbind(1, S[, -ncol(S)]); inc <- Sm * (-t(apply(log(cbind(1, s1)), 1, diff))); inc[!is.finite(inc)] <- 0
    out[k, , ] <- t(apply(inc, 1, cumsum))[, j] }
  out }
a <- apply(cif_draws(FITS$F[[PR]], FITS$D[[PR]], XFv, XDv, c(12, 24), 100, step = 0.25), c(2, 3), mean)
b <- apply(cif_draws(FITS$F[[PR]], FITS$D[[PR]], XFv, XDv, c(12, 24), 100, step = 0.02), c(2, 3), mean)
l <- apply(left_riemann(FITS$F[[PR]], FITS$D[[PR]], XFv, XDv, c(12, 24), 100), c(2, 3), mean)
c2 <- apply(cif2_draws(FITS$F[[PR]], FITS$D[[PR]], XFv, XDv, c(12, 24), 300, seed = 99)$F1, c(2, 3), mean)
c1 <- apply(cif2_draws(FITS$F[[PR]], FITS$D[[PR]], XFv, XDv, c(12, 24), 300, seed = 7)$F1, c(2, 3), mean)
z <- cif2_draws(FITS$F[[PR]], FITS$D[[PR]], XFv, XDv, c(12, 24), 200)
OUT$cif_numeric <- list(step_maxabs = max(abs(a - b)), step_meanabs = mean(abs(a - b)), pairing_maxabs = max(abs(c2 - c1)), sum_check_max = max(abs(1 - z$F1 - z$F2 - z$S)),
  leftriemann_maxabs = max(abs(l - b)), leftriemann_meanabs = mean(abs(l - b)), leftriemann_mean24 = mean(l[, 2]), exact_mean24 = mean(b[, 2]))
write_json(OUT, "results/main/diagnostics.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("68 done\n"); str(OUT$rerun_sd_ratio); str(OUT$cif_numeric); str(OUT$ppc_os$coverage); str(OUT$ppc_fail$coverage); str(OUT$ppc_death$coverage)
