# Manuscript: Computational Statistics & Data Analysis (CSDA)

Source for the CSDA submission. Not part of the R package build
(`paper/` is listed in `.Rbuildignore`).

## Manuscript files

- `uddbart-csda.tex` — the manuscript (Elsevier `elsarticle`, author-year).
- `highlights.tex` — the required Highlights (3-5 bullets, <= 85 chars each).
- `uddbart.bib` — bibliography (author-year keys).

## Reproducible analysis (R)

- `R-common.R` — shared helpers: the three competing dynamic-prediction models
  (U-DDBART-IC, landmark Cox, discrete-time logistic GLM) and the IPCW scoring.
- `simulation-study.R` — simulation study. Generative parameters are calibrated
  to the real CML cohort; two data-generating mechanisms (threshold and a known
  discrete-time hazard, the latter giving closed-form true risk for coverage),
  three competing models, and a misspecified (curved-trajectory) scenario.
  Writes `results-simulation.csv` and `results-coverage.csv`.
- `application-cml.R` — application to the bundled real CML cohort: 5-fold
  cross-validated dynamic prediction versus the same baselines, IPCW scoring,
  calibration and risk-stratified Kaplan-Meier. Writes
  `results-application.csv` and the `figure-cml-*.pdf` figures.
- `run-all.R` — driver that sources both analysis scripts.

```r
# from the package root
source("paper/run-all.R")
```

Requires the `uddbart` and `survival` packages. The simulation dominates
runtime; reduce `N_REP` in `simulation-study.R` for a quick pass. After running,
paste `results-simulation.csv`, `results-coverage.csv` and
`results-application.csv` into Tables 1-3 of `uddbart-csda.tex` (the placeholder
notes mark the locations) and include the generated figures.

## Build the PDF

Obtain the Elsevier `elsarticle` class (bundled with most TeX distributions),
then:

```sh
cd paper
pdflatex uddbart-csda
bibtex   uddbart-csda
pdflatex uddbart-csda
pdflatex uddbart-csda
```

## Submission checklist (CSDA / Elsevier)

- Manuscript in `elsarticle` format with line numbers for review (done).
- Separate Highlights file (`highlights.tex`).
- Abstract and keywords (in the front matter).
- Declaration of interest and data-availability statements (add at submission).
- Fill Tables 1-3 and the figures from the analysis scripts before submission.
