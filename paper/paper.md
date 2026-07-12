---
title: "uddbart: Dynamic interval-censored risk prediction from irregular longitudinal biomarkers"
tags:
  - R
  - Bayesian additive regression trees
  - dynamic prediction
  - interval censoring
  - longitudinal biomarkers
  - survival analysis
authors:
  - name: Xulin Pan
    orcid: 0000-0002-1072-2539
    affiliation: 1
affiliations:
  - name: The Pennsylvania State University, University Park, Pennsylvania, USA
    index: 1
bibliography: paper.bib
---

# Summary

Clinical biomarkers are often measured at irregular, patient-specific times, whereas outcomes such as treatment response, relapse, or disease progression are detected only during follow-up visits. The event time may therefore be known only to lie between two visits. `uddbart` is an R package for dynamic prediction in this setting. It summarizes each patient's observed biomarker history at a landmark time, estimates a flexible discrete-time hazard using Bayesian additive regression trees (BART), reconstructs survival probabilities, and returns horizon-specific event risks with posterior uncertainty.

The package provides an end-to-end workflow for data simulation, construction of landmark-specific predictors, model fitting, dynamic prediction, calibration assessment, and time-dependent performance evaluation. It is intended for researchers analyzing longitudinal monitoring data with interval- or right-censored outcomes, including applications in oncology, chronic disease management, and treatment-response monitoring.

# Statement of need

Dynamic prediction from irregular longitudinal biomarkers and interval-censored outcomes requires several operations that are usually handled separately: transforming variable-length histories into predictors, constructing discrete-time risk sets, estimating event hazards, converting hazards to survival probabilities, and evaluating predictions under censoring.

Existing R software addresses important subsets of this problem. Joint-modeling packages support dynamic prediction from longitudinal and time-to-event data, but typically require parametric longitudinal submodels and structured association terms [@rizopoulos2016jm]. Landmarking offers a pragmatic alternative but leaves the longitudinal summary and hazard specification to the analyst [@vanhouwelingen2007landmark]. Packages such as `icenReg` focus on interval-censored survival models [@andersonbergman2017icenreg], while BART implementations provide flexible nonlinear regression without a complete interface for dynamic prediction from irregular histories [@chipman2010bart; @sparapani2016bart].

`uddbart` fills this software gap by integrating these components in a single reproducible workflow. Its principal contribution is not a claim that BART must outperform simpler models, but a modular implementation that allows nonlinear hazard estimation, posterior uncertainty quantification, dynamic landmark prediction, and common evaluation of competing methods.

# Software design

The main function, `uddbart()`, accepts two linked data objects:

1. a long-format biomarker table containing subject identifiers, observation times, and biomarker values; and
2. a subject-level event table containing interval endpoints or right-censoring information.

The internal workflow is divided into inspectable stages:

- `construct_latent_state()` summarizes the biomarker history available at each landmark;
- `prepare_uddbart_data()` expands subjects over a follow-up grid and constructs the interval risk set;
- `fit_bart_hazard()` estimates conditional interval hazards using a logit-link BART model;
- `compute_survival_from_hazard()` converts interval hazards into survival probabilities;
- `predict.uddbart()` returns subject-specific risks over one or more prediction horizons; and
- `brier_score()`, `auc_td()`, and `calibration_table()` evaluate predictive performance.

The default landmark representation contains interpretable summaries of the observed trajectory: current, baseline, and previous biomarker values; the most recent visit gap; local slope; cumulative decline; best observed value; elapsed monitoring time; and number of visits. This stage is deliberately modular so that users can replace or extend the feature construction while retaining the downstream hazard, survival, prediction, and evaluation components.

For subject \(i\), let \(H_i(t)\) denote the biomarker history observed through landmark time \(t\), and let \(Z_i(t)\) be its fixed-dimensional summary. On a grid \(0=a_0<a_1<\cdots<a_K\), the package models the conditional interval hazard as

\[
\operatorname{logit}(\lambda_{ik})
=
f\{Z_i(a_{k-1}),a_k\},
\]

where \(f\) is represented by a BART ensemble [@chipman2010bart]. Discrete survival is

\[
S_i(a_k)=\prod_{\ell \leq k}(1-\lambda_{i\ell}),
\]

and the dynamic event risk over horizon \(\tau\) is

\[
\pi_i(t,\tau)
=
1-\frac{S_i(t+\tau)}{S_i(t)}.
\]

Predictions are calculated for each retained posterior draw, allowing posterior means, quantiles, and credible intervals to be returned directly.

# Example workflow

A complete simulated analysis requires only a few commands:

```r
library(uddbart)

sim <- simulate_uddbart_data(n = 300, seed = 1)

fit <- uddbart(
  long_data = sim$long,
  event_data = sim$event,
  grid_by = 3,
  ntree = 50,
  ndpost = 500,
  nskip = 250,
  seed = 1
)

newdata <- data.frame(
  patient_id = sim$event$patient_id[1:3],
  landmark = 12
)

pred <- predict(
  fit,
  long_data = sim$long,
  newdata = newdata,
  horizon = c(6, 12, 24)
)

brier_score(pred, sim$event)
auc_td(pred, sim$event)
calibration_table(pred, sim$event, horizon = 24)
```

The package also provides `print()`, `summary()`, and `plot()` methods for fitted models and predictions. The simulator supports threshold-crossing and discrete-hazard data-generating mechanisms, enabling reproducible examples, regression tests, and methodological comparisons.

# Research use and validation

`uddbart` includes anonymized chronic myeloid leukemia monitoring data as a realistic example of irregular longitudinal measurement and interval-censored response. The accompanying workflow demonstrates dynamic prediction of deep molecular response from serial BCR--ABL measurements. Because the cohort is small, the example is presented as a demonstration of the software interface rather than evidence of clinical utility.

Simulation workflows compare `uddbart` with landmark Cox and discrete-time logistic baselines. These comparisons verify that the implementation behaves sensibly under known data-generating mechanisms and demonstrate how competing models can be assessed through a common prediction interface. Performance measures include inverse-probability-of-censoring-weighted Brier scores, time-dependent area under the curve, and calibration summaries [@graf1999brier; @gerds2006consistent].

# Availability

`uddbart` is distributed as an open-source R package. The public repository contains the source code, function documentation, worked examples, automated tests, and scripts used to reproduce the analyses described in this paper. The package follows standard R package conventions and can be checked using `R CMD check`. Problems, feature requests, and proposed contributions can be submitted through the repository issue tracker.

A versioned release corresponding to the JOSS submission should be archived with Zenodo or an equivalent preservation service, and the resulting software DOI should be added to the repository's `CITATION.cff` file before submission.

# Acknowledgements

The author thanks package users and reviewers who provided feedback on the software and documentation.

# References
