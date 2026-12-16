<p align="center">
  <img src="images/banner.png" alt="bAFT-TACE: Bayesian survival and TACE-failure models" width="100%">
</p>

## bAFT-TACE: Bayesian Prognosis after Transarterial Chemoembolization

Code for the paper **"Bayesian Prognostic Modeling of Survival and Treatment Failure After Transarterial Chemoembolization
for Hepatocellular Carcinoma"** (Djegou & Shiha).
Repository: <https://github.com/EmmanuelMasavoDjegou/bAFT-TACE> · License: MIT · Cite: `CITATION.cff`

**bAFT-TACE** fits **B**ayesian **a**ccelerated **f**ailure **t**ime models in Stan for patients treated with **TACE**:
a gamma AFT model for overall survival, and a competing-risks pair (log-logistic AFT for TACE failure, gamma AFT for
death without failure) for the cumulative incidence of failure. Time is measured from the first TACE.

The study asks four questions:

- **RQ1. Prediction.** Does Bayesian estimation (vague or regularized horseshoe priors) predict survival and TACE failure in later patients better than maximum likelihood?
- **RQ2. Age, bilirubin and INR.** What is the probability that each has a clinically meaningful, or a negligible, effect?
- **RQ3. Individual uncertainty.** How wide are individual credible intervals, and for how many patients can a risk threshold be judged with confidence?
- **RQ4. Updating.** How many new patients are needed to adapt the models to patients treated later?

> **Patient data are not included.** The data come from a single Egyptian TACE center and cannot be shared publicly.
> To run, the scripts need the center's workbook (`data/hcc_workbook.xlsx`). The JSON files in `results/main/` contain aggregate results only.

## Files

| File | What it does |
|---|---|
| `stan/aft.stan` | Stan model: gamma or log-logistic AFT with censoring; vague, regularized-horseshoe or multivariate-normal (previous posterior) priors; pointwise log-likelihood for WAIC/LOO |
| `R/60_data.R` | Analysis data for overall survival and competing risks; development (2014–2020) and validation (2021–2023) cohorts; imputation |
| `R/61_fit_models.R` | Maximum likelihood and Bayesian fits (vague and horseshoe priors) of the three models; convergence diagnostics; WAIC and LOO |
| `R/63_validation.R` | Temporal validation of ML vs Bayesian predictions: c-index, AUC, Brier/IPA, IBS, O/E, calibration slope, paired bootstrap |
| `R/64_age_bili_inr.R` | Posterior probabilities that age, bilirubin and INR shorten survival / time to failure or have negligible effects; LOO model comparison |
| `R/65_uncertainty.R` | Individual posterior predictive distributions, 95% credible intervals and confident/uncertain classification at risk thresholds |
| `R/66_updating.R` | Bayesian updating with the first 25–150 new patients (recalibration and full update); evaluation in later patients |
| `R/utils_bayes.R` | Fitting (rstan), back-transformation, posterior predictive survival and cumulative incidence |
| `R/utils_cr.R`, `R/utils_flexsurv.R`, `R/utils_models.R`, `R/utils_data.R`, `R/utils_metrics.R` | Competing-risks tools, maximum likelihood fitters, data reading, imputation and performance measures |
| `run_all.sh` | Compiles the Stan model and runs everything in order |

## How to run

1. Place the center's workbook in `data/hcc_workbook.xlsx` (not distributed).
2. Run `bash run_all.sh` (about 2 hours on 2 cores; most of it MCMC).

**Requirements:** R 4.3.3 with `rstan`, `loo`, `survival`, `flexsurv` 2.4.0, `riskRegression` 2023.12.21, `cmprsk`, `prodlim`, `mice` 3.16.0,
`readxl`, `jsonlite` and a C++ toolchain. Exact versions are in `results/main/session_info.txt`.

## Main results

- **Prediction (RQ1):** with vague priors, Bayesian estimates and predictions reproduced maximum likelihood. The horseshoe prior slightly improved failure prediction (AUC 0.620 vs 0.615; calibration slope 0.68 vs 0.62) but compressed survival predictions (slope 1.20 vs 1.05). No difference was significant.
- **Age, bilirubin, INR (RQ2):** bilirubin very probably shortens survival (P = 0.98) and time to failure (P = 0.96). Age most probably has a negligible effect on survival (P = 0.70). INR remains uncertain.
- **Individual uncertainty (RQ3):** median width of 95% credible intervals was 17 points for 24-month survival and 16 for 24-month failure risk. 61 and 85 of 385 later patients could not be placed confidently on either side of illustrative thresholds.
- **Updating (RQ4):** recalibration with about 100 new patients corrected survival predictions (O/E 0.99). Recalibration did not stabilize failure predictions. A full update without discounting changed the models little.

## Notes

- MCMC: 4 chains, 1,000 burn-in and 2,500 sampling iterations each (10,000 draws); all R-hat ≤ 1.001. Horseshoe fits use `adapt_delta = 0.999`; at most 3 divergent transitions per 10,000 draws remained.
- If a chain fails to initialize, all chains are refitted from zero initial values.
- Covariates are standardized with development means and SDs; results are reported on the original scale.

## Contact

Emmanuel Djegou, Ph.D. (emmanueldjegou5@gmail.com) · Ahmed Shiha, Ph.D. (Ahmedgshiha@gmail.com)
