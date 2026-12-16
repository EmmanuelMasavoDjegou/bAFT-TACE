# 64_age_bili_inr.R : do age, bilirubin and INR matter? Posterior probabilities (Collett Section 16.5.3) and LOO/WAIC model
# comparison (Section 16.8), for overall survival and for TACE failure. Vague priors throughout.
#   Clinically meaningful changes: age +10 years, bilirubin doubled, INR +0.2.
#   Region of practical equivalence (negligible effect): time ratio between 0.95 and 1.05 for that change.
source("R/utils_bayes.R"); D <- readRDS("data/_bayes_data.rds"); Q <- list()
UNIT <- c(age = 10, lbili = log(2), inr = 0.2); ROPE <- c(0.95, 1.05)
run <- function(data, time, ev, SEL, spec, fam) { X <- design(data, SEL, spec); fit_bayes(data[[time]], ev, X, fam, "vague") }
prob_tab <- function(M, vars) do.call(rbind, lapply(vars, function(v) { b <- M$draws[, v] * UNIT[[v]]; tr <- exp(b)
  data.frame(var = v, TR = median(tr), lo = quantile(tr, .025), hi = quantile(tr, .975), p_shorter = mean(tr < 1), p_negligible = mean(tr > ROPE[1] & tr < ROPE[2]),
    p_meaningful_shorter = mean(tr <= ROPE[1]), row.names = NULL) }))
cmp_tab <- function(L) { lc <- loo_compare(lapply(L, `[[`, "loo_obj")); data.frame(model = rownames(lc), elpd_diff = lc[, "elpd_diff"], se_diff = lc[, "se_diff"],
  waic = sapply(L[rownames(lc)], function(z) z$waic["waic", 1]), row.names = NULL) }
# ---- overall survival: the pre-specified model plus age and INR (bilirubin already included) ----
os <- D$os_dev; ev <- os$status
L <- list(base = run(os, "time", ev, OS_SEL, SPEC$OS, "gamma"), plus_age = run(os, "time", ev, c(OS_SEL, "age"), SPEC$OS, "gamma"),
          plus_inr = run(os, "time", ev, c(OS_SEL, "inr"), SPEC$OS, "gamma"), minus_bili = run(os, "time", ev, setdiff(OS_SEL, "lbili"), SPEC$OS, "gamma"))
full <- run(os, "time", ev, c(OS_SEL, "age", "inr"), SPEC$OS, "gamma")
Q$os <- list(prob = prob_tab(full, c("age", "lbili", "inr")), loo = cmp_tab(L), diag = full$diag)
# ---- TACE failure: the cause-specific failure model (age and bilirubin included) plus INR ----
cr <- D$cr_dev; evf <- as.integer(cr$cause == 1)
L2 <- list(base = run(cr, "ctime", evf, F_SEL, SPEC$F, "loglogistic"), plus_inr = run(cr, "ctime", evf, c(F_SEL, "inr"), SPEC$F, "loglogistic"),
           minus_age = run(cr, "ctime", evf, setdiff(F_SEL, "age"), SPEC$F, "loglogistic"), minus_bili = run(cr, "ctime", evf, setdiff(F_SEL, "lbili"), SPEC$F, "loglogistic"))
full2 <- run(cr, "ctime", evf, c(F_SEL, "inr"), SPEC$F, "loglogistic")
Q$failure <- list(prob = prob_tab(full2, c("age", "lbili", "inr")), loo = cmp_tab(L2), diag = full2$diag)
# posterior densities for the figure
saveRDS(list(os = full$draws[, c("age", "lbili", "inr")], failure = full2$draws[, c("age", "lbili", "inr")]), "results/main/abi_draws.rds")
cairo_pdf("results/main/fig/age_bili_inr.pdf", width = 10, height = 3.4); par(mfrow = c(1, 3), mar = c(4, 4.2, 2.2, 1), cex = .8)
DR <- readRDS("results/main/abi_draws.rds"); nm <- c(age = "Age (+10 years)", lbili = "Bilirubin (doubling)", inr = "INR (+0.2)")
for (v in names(nm)) { a <- density(exp(DR$os[, v] * UNIT[[v]])); b <- density(exp(DR$failure[, v] * UNIT[[v]]))
  plot(NA, xlim = range(c(a$x, b$x)), ylim = c(0, max(a$y, b$y)), xlab = "Time ratio", ylab = "Posterior density")
  rect(ROPE[1], 0, ROPE[2], max(a$y, b$y) * 1.1, col = "grey92", border = NA); abline(v = 1, lty = 3)
  lines(a, col = "#1f4e79", lwd = 2); lines(b, col = "#c0504d", lwd = 2)
  legend("topright", c("Overall survival", "Time to TACE failure", "Negligible (0.95-1.05)"), col = c("#1f4e79", "#c0504d", "grey85"), lwd = c(2, 2, 8), bty = "n", cex = .75)
  title(sprintf("(%s) %s", letters[match(v, names(nm))], nm[v]), adj = 0, cex.main = 1) }
dev.off()
write_json(Q, "results/main/age_bili_inr.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("64 done\n"); print(Q$os$prob, digits = 3); print(Q$os$loo, digits = 3); print(Q$failure$prob, digits = 3); print(Q$failure$loo, digits = 3)
