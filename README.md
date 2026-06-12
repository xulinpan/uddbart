# uddbart

<!-- badges: start -->
[![R-CMD-check](https://github.com/xulinpanias/uddbart/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/xulinpanias/uddbart/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

**Unified Dynamic Deep BART for Interval-Censored Survival (U-DDBART-IC)**

`uddbart` is a unified latent-state Bayesian nonparametric survival framework
for irregularly sampled longitudinal biomarker data with interval-censored
event times. The data flow is

> biomarker history `H(t)` → latent state `Z(t)` → interval hazard `λ(t)` →
> survival `S(t)` → event `T`

On a discrete follow-up grid `0 = a₀ < a₁ < … < a_K`, the interval hazard is a
**logit-link BART** (`BART::lbart`),

```
logit(λ_ik) = f_BART(Z_ik, a_k),     S_i(a_k) = ∏_{ℓ≤k} (1 − λ_iℓ),
```

the interval-censored likelihood is `[S(L) − S(R)]^δ · [S(C)]^(1−δ)`, and the
dynamic prediction target is `π_i(t, τ) = 1 − S_i(t+τ) / S_i(t)`.

The method is motivated by predicting time to deep molecular response (MR4.5)
from BCR-ABL monitoring in chronic myeloid leukaemia (CML); an anonymised CML
cohort is bundled.

## Pipeline

| Function | Role |
|---|---|
| `simulate_uddbart_data()` | simulate irregular biomarkers + interval-censored events |
| `prepare_uddbart_data()` | discrete grid + interval risk set with event indicators |
| `construct_latent_state()` | engineered latent state `Z` (9 trajectory features) |
| `fit_bart_hazard()` | logit-link BART interval hazard |
| `compute_survival_from_hazard()` | discrete-time survival `S(a_k)` |
| `interval_survival_likelihood()` | interval-censored (log-)likelihood |
| `uddbart()` | end-to-end fit |
| `predict.uddbart()` | dynamic landmark risk `π(t, τ)` |
| `brier_score()`, `auc_td()`, `calibration_table()` | IPCW predictive-performance evaluation |

## Installation

```r
# install.packages("remotes")
remotes::install_github("xulinpanias/uddbart")
```

## Quick start

```r
library(uddbart)
sim <- simulate_uddbart_data(n = 150, seed = 1)
fit <- uddbart(sim$long, sim$event, grid_by = 3,
               ntree = 50, ndpost = 200, seed = 1)

nd <- data.frame(patient_id = sim$event$patient_id[1:3], landmark = 12)
predict(fit, sim$long, nd, horizon = c(6, 12, 24))
```

See `vignette("uddbart")` and `?cml_data` for the bundled real CML cohort. An
R Journal manuscript and a reproducible replication script (simulation study
versus a landmark Cox baseline, plus the CML application) are in `paper/`.

## Roadmap

Version 0.1 (this release) uses engineered latent-state features. Version 0.2
will add a recurrent (GRU) latent-state encoder; version 0.3 a fully Bayesian
latent-state model with posterior sampling and credible intervals throughout.

## License

MIT © Xulin Pan
