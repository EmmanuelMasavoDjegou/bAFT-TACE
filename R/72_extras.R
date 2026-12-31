# 72_extras.R : small descriptive quantities used in the text (no model fitting): time ratios per SD of the maximum likelihood
# fits (for the prior justification) and the posterior SDs of the primary fits on the standardized scale.
source("R/utils_bayes.R"); FITS <- readRDS("results/main/fits.rds"); R <- list()
for (m in c("OS", "F", "D")) { M <- FITS[[m]]$vague; ml <- FITS[[m]]$ML$par; tr <- exp(ml[M$terms] * M$scl[M$terms])
  R$tr_sd[[m]] <- as.list(tr); R$post_sd_std[[m]] <- as.list(apply(M$zdraws[, -c(1, ncol(M$zdraws))], 2, sd)) }
all <- unlist(lapply(R$tr_sd, unlist)); k <- which.max(abs(log(all))); R$max_tr_sd <- list(value = unname(all[k]), term = names(all)[k])
write_json(R, "results/main/extras.json", auto_unbox = TRUE, digits = 6, pretty = TRUE); print(R$max_tr_sd); print(round(all, 3))
