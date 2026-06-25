# Manuscript: The R Journal

Source for an R Journal contributed-article submission describing the
\CRANpkg{uddbart} package. Not part of the R package build (`paper/` is in
`.Rbuildignore`).

## Manuscript files (R Journal)

- `RJwrapper.tex` — R Journal wrapper; loads the style and `\input`s the article.
- `uddbart-rj.tex` — the article body (software-centric: package, method,
  code walkthrough, illustrations).
- `uddbart.bib` — bibliography (author-year keys).

An earlier Elsevier/CSDA-formatted version, `uddbart-csda.tex` (+
`highlights.tex`), is retained for reference but is not the target venue.

## Reproducible analysis (R)

- `R-common.R` — shared helpers: the three competing dynamic-prediction models
  (U-DDBART-IC, landmark Cox, discrete-time logistic GLM) and the IPCW scoring.
- `simulation-study.R` — simulation calibrated to the real CML cohort; threshold
  and known-hazard mechanisms (the latter giving closed-form true risk for
  coverage), three models, and a misspecified (curved) variant. Writes
  `results-simulation.csv` and `results-coverage.csv`.
- `application-cml.R` — 5-fold cross-validated dynamic prediction on the bundled
  CML cohort vs the same baselines, with calibration and risk-stratified
  Kaplan-Meier. Writes `results-application.csv` and `figure-cml-*.pdf`.
- `run-all.R` — driver.

```r
# from the package root, with the current source loaded
devtools::load_all(".")          # ensures evaluation functions are available
source("paper/run-all.R")
```

Requires `uddbart` and `survival`. Numbers in Tables 1-3 and the figures are
produced by these scripts (already inserted into `uddbart-rj.tex`).

## Build the PDF

Obtain the R Journal style files (`RJournal.sty`, `Rjournal.cls`, logo) from the
R Journal author guidelines (https://journal.r-project.org/share/author-guide.pdf)
and place them beside `RJwrapper.tex`, then:

```sh
cd paper
pdflatex RJwrapper
bibtex   RJwrapper
pdflatex RJwrapper
pdflatex RJwrapper
```

A modern alternative is the `rjtools` package, which builds the article from an
R Markdown source; the `.tex` here can be ported to that template if preferred.

## Submission notes (R Journal)

- Article in R Journal format, software-centric, with a reproducible code
  walkthrough and illustrations (done).
- The package should be on CRAN at acceptance; ensure `R CMD check --as-cran`
  is clean and the GitHub repository is public.
- Position against existing packages (JMbayes2, BART, discSurv, icenReg,
  dynpred) is in the introduction.
