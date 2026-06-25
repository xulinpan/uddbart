# R Journal submission: uddbart

Contents of the submission zip (keep total < 10 MB):

- `uddbart.Rmd`        - the article (rjtools R Markdown; knit to PDF + HTML)
- `uddbart.bib`        - bibliography (only the references cited)
- `figure-cml-calibration.pdf`, `figure-cml-km.pdf` - figures used by the article
- `motivation-letter.txt` - cover letter
- `_Rpackages.txt`     - R packages needed to reproduce
- `repro/`             - reproducibility scripts (R-common.R, simulation-study.R,
                         application-cml.R, run-all.R); `N_REP = 5` so a reviewer
                         can reproduce in under ten minutes

## Build the article (produces the PDF the R Journal needs)

```r
install.packages("rjtools")          # if needed
rmarkdown::render("uddbart.Rmd")     # -> uddbart.pdf and uddbart.html
```

If the YAML is rejected by rjtools, generate a fresh skeleton with
`rjtools::create_article()` and paste the body of `uddbart.Rmd` into it; the
content and metadata are ready to drop in.

## Pre-submission checks

```r
rjtools::initial_check_article(".")  # title case, sections, spelling, packages, etc.
```

## Reproduce results

```r
# from the package root, with the package loaded
devtools::load_all(".")
source("paper/rj-submission/repro/run-all.R")
```

## Submit

1. Ensure the uddbart package is on CRAN (the R Journal checker requires the
   proposed package to be available on CRAN or Bioconductor).
2. Zip the files above (article PDF + sources + repro + letter + _Rpackages.txt).
3. Upload via the R Journal form: https://forms.gle/Eqkf6cFJM3mjuxZUA
