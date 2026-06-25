## R CMD check result

This is an updated submission: uddbart 0.2.0.

* 0 errors | 0 warnings | 1 note

## Notes

* This is a new/updated submission.

## Resubmission

The Description field has been expanded to provide a fuller one-paragraph
summary of the package functionality and implemented methods, including the
U-DDBART-IC dynamic prediction workflow, interval-censored endpoints, latent
trajectory features, optional BART/GLM/VI hazard engines, posterior or bootstrap
landmark predictions, simulation tools, evaluation metrics and example CML data.

## Notes for the reviewer

* The package does not change global state. Functions that accept a `seed`
  argument (`simulate_uddbart_data()`, `fit_bart_hazard()`, and `uddbart()` via
  the former) seed the RNG only for reproducibility and restore the caller's
  `.Random.seed` on exit (see `.use_local_seed()` in `R/utils.R`).
* Model-fitting examples are wrapped in `\donttest{}` and kept small
  (`ntree = 20`, `ndpost = 50`) so they run quickly when executed with
  `--run-donttest`. Lightweight functions (data preparation, latent-state
  construction, survival accumulation, the interval-censored likelihood, grid
  construction) have plain, always-run examples.
* Longer integration tests use `skip_on_cran()`; unit tests for the data
  pipeline, survival accumulation and the closed-form interval-censored
  likelihood run unconditionally.
* `BART` is optional. When it is unavailable, `fit_bart_hazard()` uses a
  `stats::glm()` fallback, and `uddbart(engine = "vi")` provides a lightweight
  BART-free UDDBART-VI workflow.
* The bundled CML datasets are anonymised, small (< 10 kB total) and
  gzip-compressed; `data-raw/prepare_datasets.R` regenerates them from the
  source CSVs.
* No non-ASCII characters in R code or documentation.

## Downstream dependencies

This is a new release, so there are no downstream dependencies.
