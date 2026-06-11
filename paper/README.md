# Manuscript: Computational Statistics & Data Analysis (CSDA)

Source for the CSDA submission. Not part of the R package build
(`paper/` is listed in `.Rbuildignore`).

## Files

- `uddbart-csda.tex` — the manuscript (Elsevier `elsarticle`, author-year).
- `highlights.tex` — the required Highlights (3-5 bullets, <= 85 chars each).
- `uddbart.bib` — bibliography (author-year keys).
- `uddbart-replication.R` — reproduces the simulation study and the CML
  application; writes `results-simulation.csv` and `figure-cml-calibration.pdf`.

## Build

1. Generate the results and figure (requires the `survival` package):

   ```r
   source("paper/uddbart-replication.R")
   ```

   Paste the contents of `results-simulation.csv` into Table 1 of
   `uddbart-csda.tex` (the placeholder note marks the location), and include
   `figure-cml-calibration.pdf` in the application section.

2. Obtain the Elsevier `elsarticle` class (bundled with most TeX distributions,
   or from <https://www.elsevier.com/authors/policies-and-guidelines/latex-instructions>),
   then:

   ```sh
   cd paper
   pdflatex uddbart-csda
   bibtex   uddbart-csda
   pdflatex uddbart-csda
   pdflatex uddbart-csda
   ```

## Submission checklist (CSDA / Elsevier)

- Manuscript in `elsar