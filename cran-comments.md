## Submission

This is an updated submission: uddbart 0.2.0.

## Test environments

* local: R 4.4.x
* win-builder: R-release, R-devel
* R-hub: Windows, macOS, Ubuntu (release and devel)
* GitHub Actions (r-lib/actions): macOS, Windows, Ubuntu (release + devel)

## R CMD check results

0 errors | 0 warnings | 0 notes (target).

A NOTE flagging this as a new submission is expected. The package URL points to
the GitHub repository, which is public.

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
* `BART` is now optional. When it is unavailable, `fit_bart_hazard()` uses a
  `stats::glm()` fallback, and `uddbart(engine = "vi")` provides a lightweight
  BART-free UDDBART-VI workflow.
* The bundled CML datasets are anonymised, small (< 10 kB total) and
  gzip-compressed; `data-raw/prepare_datasets.R` regenerates them from the
  source CSVs.
* No non-ASCII characters in R code or documentation.
