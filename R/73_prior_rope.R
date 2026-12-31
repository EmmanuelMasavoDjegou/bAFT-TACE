# 73_prior_rope.R : prior probability of a negligible effect (time ratio 0.95-1.05 for the clinical change) under each prior,
# for age, bilirubin and INR in the extended models of 69_prior_sensitivity.R. Compares posterior with prior mass (no fitting).
source("R/utils_bayes.R"); set.seed(73); D <- readRDS("data/_bayes_data.rds")
UNIT <- c(age = 10, lbili = log(2), inr = 0.2)
Xo <- design(D$os_dev, c(OS_SEL, "age", "inr"), SPEC$OS); Xf <- design(D$cr_dev, c(F_SEL, "inr"), SPEC$F)
draw <- function(p, K, n, nd = 2e5) { if (p$prior == "normal") return(matrix(rnorm(nd * K, 0, p$sd), nd))
  if (p$prior == "student") return(matrix(p$sd * rt(nd * K, 3), nd))
  tau <- abs(rcauchy(nd, 0, p$p0 / (K - p$p0) / sqrt(n))); c2 <- p$s^2 / rgamma(nd, 2, 2); lam <- matrix(abs(rcauchy(nd * K)), nd)
  matrix(rnorm(nd * K), nd) * sqrt(c2 * lam^2 / (c2 + tau^2 * lam^2)) * tau }
PRI <- list(vague = list(prior = "normal", sd = 10), normal1 = list(prior = "normal", sd = 1), student = list(prior = "student", sd = .5),
            horseshoe = list(prior = "hs", p0 = 3, s = 2), hs_sparse = list(prior = "hs", p0 = 1, s = 2), hs_slab1 = list(prior = "hs", p0 = 6, s = 1))
R <- lapply(PRI, function(p) lapply(list(os = Xo, failure = Xf), function(X) { B <- draw(p, ncol(X), nrow(X))
  sapply(names(UNIT), function(v) { j <- match(v, colnames(X)); b <- B[, j] / sd(X[, v]) * UNIT[[v]]; mean(abs(b) < log(1.05)) }) }))
write_json(R, "results/main/prior_rope.json", auto_unbox = TRUE, digits = 5, pretty = TRUE); str(R)
