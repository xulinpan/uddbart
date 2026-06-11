## data-raw/prepare_datasets.R
## Reproducibly regenerate cml_long and cml_event from the source CSVs in
## data-raw/csv/. Run from the package root:  source("data-raw/prepare_datasets.R")

stopifnot(requireNamespace("usethis", quietly = TRUE))
csv <- function(f) utils::read.csv(file.path("data-raw", "csv", f),
                                   stringsAsFactors = FALSE)

lng <- csv("real_longitudinal_analysis.csv")
iv  <- csv("real_interval_survival_analysis.csv")
pat <- csv("real_patient_level_analysis.csv")

cml_long <- lng[, c("patient_id", "t_months", "log_mrd")]
rownames(cml_long) <- NULL

ids <- unique(iv$patient_id)
rows <- lapply(ids, function(pid) {
  g <- iv[iv$patient_id == pid, ]
  p <- pat[pat$patient_id == pid, ][1, ]
  delta <- as.integer(p$dmr_event)
  tte <- as.numeric(p$time_to_dmr_or_censor)
  if (delta == 1L) {
    ev <- g[g$event_interval == 1, ]
    R <- if (nrow(ev)) ev$t_end[1] else tte
    L <- if (nrow(ev)) ev$t_start[1] else max(g$t_start)
    C <- tte
  } else {
    C <- max(g$t_end); L <- C; R <- C
  }
  data.frame(patient_id = pid, L = L, R = R, C = C, delta = delta)
})
cml_event <- do.call(rbind, rows)
rownames(cml_event) <- NULL

usethis::use_data(cml_long, cml_event, overwrite = TRUE, compress = "gzip")
message("Regenerated cml_long and cml_event in data/.")
