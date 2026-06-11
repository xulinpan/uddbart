# R Journal article for uddbart

Source for the R Journal submission. Not part of the R package build
(`paper/` is listed in `.Rbuildignore`).

## Files

- `RJwrapper.tex` — wrapper that loads the R Journal style and `\input`s the article.
- `uddbart.tex` — the article body.
- `uddbart.bib` — bibliography.
- `uddbart-replication.R` — reproduces the simulation study and CML application;
  writes `results-simulation.csv` and `figure-cml-calibration.pdf`.

## Build

1. Generate the results and figure (requires the `survival` package):

   ```r
   source("paper/uddbart-replication.R")
   ```

   Insert the contents of `results-simulation.csv` into the simulation-study
   table in `uddbart.tex` (the placeholder paragraph marks where).

2. Obtain the R Journal style files (`RJournal.sty`, `Rjournal.cls` and the
   logo) from the R Journal author guidelines at
   <https://journal.r-project.org/share/author-guide.pdf> and place them
   alongside `RJwrapper.tex`, then:

   ```sh
   cd paper
   pdflatex RJwrapper
   bibtex   RJwrapper
   pdflatex RJwrapper
   pdflatex RJwrapper
   ```

A modern alternative is the `rjtools` package, which produces the article from
an R Markdown source; the `.tex` here can be ported to that template if
preferred.
