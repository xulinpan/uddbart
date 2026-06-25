arXiv source bundle for uddbart.

Files in this folder:
  RJwrapper.tex, uddbart-rj.tex, RJournal.sty, Rlogo-5.png,
  uddbart.bib, figure-cml-calibration.pdf, figure-cml-km.pdf
MISSING (generate it, see below):
  RJwrapper.bbl   <- arXiv needs the compiled bibliography

Generate the .bbl, then copy it here:

  # in R, from the paper/ folder:
  setwd("D:/study/papers/hospitalKh/cml_paper_datasets/uddbart/paper")
  tinytex::latexmk("RJwrapper.tex", clean = FALSE)   # keeps RJwrapper.bbl
  file.copy("RJwrapper.bbl", "arxiv/RJwrapper.bbl", overwrite = TRUE)

Then zip the CONTENTS of this folder (not the folder itself) and upload at
https://arxiv.org/submit . Use the metadata in arxiv-metadata.txt.
