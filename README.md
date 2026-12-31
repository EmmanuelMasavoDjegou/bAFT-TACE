<p align="center">
  <img src="images/banner.png" alt="bAFT-TACE: Bayesian survival and TACE-failure models" width="100%">
</p>

## bAFT-TACE: Bayesian Prognosis after Transarterial Chemoembolization

Code for the paper **"Bayesian Prognostic Modeling of Survival and Treatment Failure After Transarterial Chemoembolization for Hepatocellular Carcinoma"** (Shiha, Shiha & Djegou).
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

## Key terms

Plain-language definitions for readers less familiar with the statistical or the clinical vocabulary (the same definitions appear in Table 1 of the paper).

**Clinical terms**

- **AFP, varices, INR.** Alpha-fetoprotein, a blood tumor marker; esophageal varices, dilated veins caused by portal hypertension; international normalized ratio, a measure of blood clotting that reflects liver synthetic function.
- **TACE failure.** Progression judged by the treating team to be no longer suitable for further TACE, with death before failure as a competing event.
- **cTACE, mRECIST.** Conventional TACE with Lipiodol; mRECIST grades the response of the viable, contrast-enhancing tumor on imaging.

**Statistical terms**

- **Prior distribution.** What is assumed about a parameter before seeing the data; a vague prior assumes almost nothing, so the data dominate.
- **Posterior distribution.** What is known about a parameter after combining the prior with the data; summarized by its median and a 95% credible interval.
- **95% credible interval.** A range that contains the true value with 95% probability, given the model and the data; unlike a confidence interval, it can be read directly as a probability statement.
- **Posterior probability.** The probability, given the data, that a statement is true, for example that a factor shortens survival.
- **Posterior predictive probability.** A patient's predicted risk averaged over the uncertainty in all model parameters, with a credible interval for that patient.
- **Shrinkage (horseshoe) prior.** A prior that pulls weak effects towards zero while leaving strong effects largely unchanged, to limit overfitting.
- **Negligible effect.** Here, a time ratio between 0.95 and 1.05, that is, a change of less than 5% in survival time.
- **WAIC, LOO.** Estimates of how well a model would predict new patients from the same population, used to compare models.
- **MCMC, R-hat.** The simulation method used to draw from the posterior; R-hat close to 1 indicates that the simulations have converged.
- **Recalibration, full update.** Two ways to adapt a model to new patients: re-estimating only its baseline (intercept and scale), or updating all coefficients.
- **Time ratio.** The factor by which a characteristic multiplies the time to an event; 0.8 means a 20% shorter time.
- **Discrimination, calibration.** How well the model ranks patients by risk (c, AUC), and how well predicted risks agree with observed risks (O/E and calibration slope, both ideally 1).
- **Brier score, IPA.** Average squared error of predicted probabilities (lower is better), and its percentage reduction relative to predicting the average risk for everyone.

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
| `R/67_export_draws.R` | Writes the vague-prior posterior draws (model parameters only) used by the calculator |
| `R/68_diagnostics.R` | MCMC diagnostics (rank-normalized R-hat, bulk/tail ESS, MCSE, E-BFMI, tree depth), trace and rank plots, posterior predictive checks, numerical checks of the cumulative incidence |
| `R/69_prior_sensitivity.R` | Prior sensitivity audit: N(0,1), Student-t(3,0,0.5) and two alternative horseshoe priors; prior predictive check; temporal validation, individual uncertainty and age/bilirubin/INR under each prior |
| `R/70_model_uncertainty.R` | Model-structure uncertainty: gamma, Weibull, log-normal and log-logistic families with LOO and stacking; horseshoe on all 19 candidates |
| `R/71_updating_sensitivity.R` | Exploratory updating sensitivity: random update samples, random ordering, alternative partitions, calendar drift, discounted full update, bootstrap O/E |
| `R/72_extras.R`, `R/73_prior_rope.R` | Time ratios per SD of the ML fits; prior probability of a negligible effect under each prior |
| `R/74_loo_diagnostics.R` | Pareto-k diagnostics of every PSIS-LOO estimate (primary, family and full-candidate fits) |
| `stan/aft_ext.stan`, `R/utils_ext.R` | Extended Stan model (Weibull and log-normal families, Student-t prior) and helpers for the sensitivity analyses |
| `R/calculator_bAFT.R`, `results/posterior/*.csv` | Calculator (base R only) giving posterior predictive survival and TACE-failure risk with 95% credible intervals, from the posterior draws (model parameters only; no patient data) |
| `R/utils_bayes.R` | Fitting (rstan), back-transformation, posterior predictive survival and cumulative incidence |
| `R/utils_cr.R`, `R/utils_flexsurv.R`, `R/utils_models.R`, `R/utils_data.R`, `R/utils_metrics.R` | Competing-risks tools, maximum likelihood fitters, data reading, imputation and performance measures |
| `run_all.sh` | Compiles the Stan model and runs everything in order |

## Using the models for one patient

`R/calculator_bAFT.R` needs only base R and the posterior draws in `results/posterior/`. Values come from the pre-procedural assessment before the first TACE.

```r
source("R/calculator_bAFT.R")
bAFT_predict(age = 60, afp = 25, albumin = 3.5, bilirubin = 1.1, creatinine = 0.9, hemoglobin = 12.5, platelets = 120,
             size = 5, smoking = 0, multiple = 1, varices = 0, diabetes = 1)
# survival 82% (77-87%) at 1 y, 55% (45-63%) at 2 y; failure 19% (15-23%) at 1 y, 34% (27-40%) at 2 y
```

Units: age years, AFP ng/mL, albumin and hemoglobin g/dL, bilirubin and creatinine mg/dL, platelets 10^9/L, size cm, binary inputs 0/1. See the Clinical implications section of the paper before clinical use.

## Priors

Covariates are centered and scaled with the development means and standard deviations, and the priors refer to the standardized coefficients αⱼ.

- **Vague prior:** αⱼ, the intercept μ and log σ each ~ Normal(0, 10²).
- **Regularized horseshoe prior** (Piironen and Vehtari, 2017), for the coefficients only (intercept and log σ keep the vague prior):
  - αⱼ ~ Normal(0, τ² λ̃ⱼ²), with λ̃ⱼ² = c² λⱼ² / (c² + τ² λⱼ²);
  - λⱼ ~ half-Cauchy(0, 1) and τ ~ half-Cauchy(0, τ₀), with τ₀ = p₀ / {(p − p₀) √n} and a prior guess of p₀ = 3 relevant predictors among p;
  - c² ~ Inverse-Gamma(ν/2, ν s²/2) with slab scale s = 2 and ν = 4 degrees of freedom.
- **Updating:** recalibration re-estimates μ and log σ with normal priors centered on their development values (standard deviations 1 and 0.5); the full update uses a multivariate normal approximation of the development posterior as the prior for all parameters.

These are implemented in `stan/aft.stan` and `R/utils_bayes.R` (`hs_tau0()` and the prior arguments of the fitting function).

## How to run

1. Place the center's workbook in `data/hcc_workbook.xlsx` (not distributed).
2. Run `bash run_all.sh` (about 2 hours on 2 cores for the primary analyses, scripts 60-67; the sensitivity analyses 68-73 add about 4 hours).

**Requirements:** R 4.3.3 with `rstan`, `loo`, `survival`, `flexsurv` 2.4.0, `riskRegression` 2023.12.21, `cmprsk`, `prodlim`, `mice` 3.16.0,
`readxl`, `jsonlite` and a C++ toolchain. Exact versions are in `results/main/session_info.txt`.

## Main results

- **Prediction (RQ1):** with vague or weakly informative priors, Bayesian estimates and predictions reproduced maximum likelihood. The horseshoe prior slightly improved failure prediction (AUC 0.619 vs 0.611; calibration slope 0.66 vs 0.58) but compressed survival predictions (slope 1.11 vs 0.98). No difference was clinically relevant; 3 of 20 comparisons with maximum likelihood reached nominal significance, all very small.
- **Age, bilirubin, INR (RQ2):** under all six priors, bilirubin probably shortens survival (P = 0.97-0.99) and time to failure (P = 0.92-0.99); age probably has a negligible effect on survival (P = 0.70-0.89); the data are uninformative about INR (under the horseshoe the posterior probability of a negligible effect stays close to its prior value). For failure, these conclusions are conditional on the selected model.
- **Individual uncertainty (RQ3):** median width of 95% credible intervals was 17 points for 24-month survival and 18 for 24-month failure risk; 61 and 87 of 381 later patients could not be placed confidently on either side of illustrative thresholds.
- **Updating (RQ4):** recalibration corrected survival predictions when update and test patients came from the same period, but no reliable minimum number of patients emerged (random samples of 100 from the earliest patients typically over-corrected). Recalibration did not improve failure predictions in any design.
- **Model checks:** all fits converged (R-hat <= 1.01); all PSIS-LOO estimates reliable (max Pareto k 0.60). The gamma survival model passed posterior predictive checks; the failure model did not reproduce risk-group-specific incidence. For survival the gamma family is modestly preferred over Weibull and log-logistic; for failure the family is not identified (stacking spreads weight over log-normal, gamma and log-logistic).

## Notes

- MCMC: 4 chains, 1,000 warm-up and 2,500 sampling iterations each (10,000 draws); rank-normalized R-hat <= 1.002, bulk ESS >= 4,729, tail ESS >= 2,531. Horseshoe fits use `adapt_delta = 0.999`; at most 2 divergent transitions per 10,000 draws remained.
- Updating fits start at the prior mean (`init_at_prior = TRUE`): with random initial values one chain of a small recalibration fit stalled where the gamma survival function is slow to evaluate. Convergence of every updating fit is recorded in `results/main/updating.json`.
- The cumulative incidence is integrated with hazards held constant within 0.25-month steps (`cif_grid()` in `R/utils_bayes.R`), which keeps F1 + F2 + S1*S2 = 1 exactly. An earlier left-Riemann version overstated F1 for high-risk patients.
- If a chain fails to initialize, all chains are refitted from zero initial values.
- Covariates are standardized with development means and SDs; results are reported on the original scale.

## Related papers

- Structure of the overall-survival model (gamma) selected in: Shiha G, Shiha A, Djegou E. *Development of an Accelerated Failure Time Model for Overall Survival After Transarterial Chemoembolization and Temporal Validation Against mHAP-III* (gAFT-TACE). Manuscript in preparation.
- Structure of the TACE-failure model (log-logistic and gamma) selected in: Shiha G, Shiha A, Djegou E. *A Competing-Risks Accelerated Failure Time Model for Predicting Treatment Failure in Patients With Hepatocellular Carcinoma Following Initial Transarterial Chemoembolization* (crAFT-TACE). Manuscript in preparation.

## Contact

Gamal Shiha (g_shiha@hotmail.com) · Ahmed Shiha, Ph.D. (Ahmedgshiha@gmail.com) · Emmanuel Djegou (emmanueldjegou5@gmail.com)
