## Driver: reproduce all manuscript results and figures.
## Run from the package root:  source("paper/run-all.R")
##
## Produces:
##   results-simulation.csv, results-coverage.csv      (simulation study)
##   results-application.csv                            (CML application)
##   figure-cml-calibration.pdf, figure-cml-km.pdf,
##   figure-cml-trajectories.pdf                        (application figures)
##
## Requires: uddbart, survival. Total runtime is dominated by the simulation
## study; reduce N_REP in simulation-study.R for a quick pass.

message("== Simulation study ==")
source("paper/simulation-study.R")

message("== CML application ==")
source("paper/application-cml.R")

message("== Done. See paper/results-*.csv and paper/figure-*.pdf ==")
