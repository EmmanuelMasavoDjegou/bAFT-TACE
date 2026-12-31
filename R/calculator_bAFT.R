# calculator_bAFT.R : Bayesian predictions for one patient from the posterior draws (vague prior), with 95% credible intervals.
# Needs only base R and the files results/posterior/*_vague_draws.csv (model parameters only; no patient data).
# Inputs, from the pre-procedural assessment before the first TACE:
#   age years, afp ng/mL, albumin g/dL, bilirubin mg/dL, creatinine mg/dL, hemoglobin g/dL, platelets 10^9/L, size = largest tumor diameter in cm,
#   smoking, multiple (more than one tumor), varices, diabetes: 0 = no, 1 = yes.
# Survival: gamma AFT. TACE failure: log-logistic AFT for failure + gamma AFT for death without failure (competing risks).
bAFT_load <- function(dir = "results/posterior") lapply(c(OS = "OS", F = "F", D = "D"), function(m) as.matrix(read.csv(file.path(dir, paste0(m, "_vague_draws.csv")), check.names = FALSE)))
bAFT_design <- function(age, afp, albumin, bilirubin, creatinine, hemoglobin, platelets, size, smoking, multiple, varices, diabetes) {
  z <- afp / 1e5
  list(OS = c(1, z^-0.5, log(z), albumin, log(bilirubin), log(creatinine), hemoglobin, size, smoking, multiple, varices, diabetes),
       F  = c(1, age, z^-0.5, log(z), log(bilirubin), size, smoking, multiple, hemoglobin, platelets),
       D  = c(1, log(afp), albumin, log(creatinine), hemoglobin, size, diabetes, varices, smoking)) }
surv_gamma <- function(eta, s, t) { a <- 1 / s^2; pgamma(a * t * exp(-eta), shape = a, lower.tail = FALSE) }
surv_llog  <- function(eta, s, t) 1 / (1 + exp((log(t) - eta) / s))
bAFT_predict <- function(..., draws = bAFT_load(), times = c(12, 24, 36), ndraw = 1000, step = 0.25) {
  x <- bAFT_design(...); N <- nrow(draws$OS); idx <- unique(round(seq(1, N, length.out = ndraw)))
  par <- function(m) { D <- draws[[m]][idx, , drop = FALSE]; list(eta = as.numeric(D[, -ncol(D)] %*% x[[m]]), s = exp(D[, ncol(D)])) }
  o <- par("OS"); f <- par("F"); d <- par("D")
  S <- sapply(times, function(t) surv_gamma(o$eta, o$s, t))                               # draws x times
  u <- round(seq(step, max(times), by = step), 8)
  # cumulative incidence: hazards constant within each 0.25-month step, so F1 + F2 + S1*S2 = 1 exactly
  F1 <- t(sapply(seq_along(idx), function(k) { s1 <- surv_llog(f$eta[k], f$s[k], u); s2 <- surv_gamma(d$eta[k], d$s[k], u)
    d1 <- -diff(log(c(1, s1))); d2 <- -diff(log(c(1, s2))); dd <- d1 + d2; w <- ifelse(dd > 1e-12, (1 - exp(-dd)) / dd, 1)
    inc <- c(1, (s1 * s2)[-length(u)]) * d1 * w; cumsum(inc)[match(round(times, 8), u)] }))
  summ <- function(A) rbind(mean = colMeans(A), lower95 = apply(A, 2, quantile, 0.025), upper95 = apply(A, 2, quantile, 0.975))
  out <- list(survival = summ(S), failure_incidence = summ(F1),
              p_2y_survival_below_50 = mean(S[, times == 24] < 0.5), p_2y_failure_above_40 = mean(F1[, times == 24] > 0.4))
  colnames(out$survival) <- colnames(out$failure_incidence) <- paste0(times, " months"); out }
if (sys.nframe() == 0) {   # worked example used in the paper
  set.seed(1); print(bAFT_predict(age = 60, afp = 25, albumin = 3.5, bilirubin = 1.1, creatinine = 0.9, hemoglobin = 12.5, platelets = 120, size = 5, smoking = 0, multiple = 1, varices = 0, diabetes = 1)) }
