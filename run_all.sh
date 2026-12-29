#!/usr/bin/env bash
# Runs the full Bayesian analysis. Requires data/hcc_workbook.xlsx (not distributed) and a C++ toolchain for rstan.
set -e; cd "$(dirname "$0")"; mkdir -p logs results/main/fig; export LC_ALL=C.UTF-8
[ -f stan/aft_compiled.rds ] || Rscript -e 'library(rstan); saveRDS(stan_model("stan/aft.stan"), "stan/aft_compiled.rds")'
for s in 60_data 61_fit_models 63_validation 64_age_bili_inr 65_uncertainty 66_updating 67_export_draws; do
  echo "== $s"; Rscript "R/$s.R" > "logs/$s.log" 2>&1 || { echo "FAILED: $s (see logs/$s.log)"; exit 1; }
done
Rscript -e 'suppressMessages({library(rstan);library(loo);library(survival);library(riskRegression);library(flexsurv);library(mice)}); sink("results/main/session_info.txt"); print(sessionInfo()); sink()'
echo "All analyses completed."
