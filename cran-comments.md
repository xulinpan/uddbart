## Test environments

* local: R 4.4.x
* (intended) win-builder: R-release, R-devel
* (intended) R-hub: Windows, macOS, Linux

## R CMD check results

0 errors | 0 warnings | 0 notes (target).

## Notes

* Model-fitting examples are wrapped in `\donttest{}` and the fitting tests use
  `skip_on_cran()` / `skip_if_not_installed("BART")` to keep check time within
  limits. Lightweight functions (data preparation, latent-state construction,
  survival accumulation, the interval-censored likelihood) are exercised
  unconditionally.
* The bundled CML datasets are anonymised, small (< 10 kB total) and
  gzip-compressed; `data-raw/prepare_datasets.R` regenerates them.
