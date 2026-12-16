# 60_data.R : analysis data (overall survival and competing risks) for the development (2014-2020) and validation (2021-2023) cohorts
source("R/utils_bayes.R"); D <- build_data(); saveRDS(D, "data/_bayes_data.rds")
E <- list(n_dev = nrow(D$os_dev), n_val = nrow(D$os_val), deaths_dev = sum(D$os_dev$status), deaths_val = sum(D$os_val$status),
  fail_dev = sum(D$cr_dev$cause == 1), fail_val = sum(D$cr_val$cause == 1), cdeath_dev = sum(D$cr_dev$cause == 2), cdeath_val = sum(D$cr_val$cause == 2))
write_json(E, "results/main/data.json", auto_unbox = TRUE, pretty = TRUE); print(unlist(E))
