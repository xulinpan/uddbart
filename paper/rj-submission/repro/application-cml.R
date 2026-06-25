## Application of U-DDBART-IC to the real CML cohort.
##
## Uses the bundled anonymised data (cml_long, cml_event): 84 imatinib-treated
## patients monitored for BCR-ABL, event = first deep molecular response
## (MR4.5). Produces K-fold cross-validated dynamic predictions from a landmark,
## compares U-DDBART-IC with a landmark Cox model and a discrete-time GLM via
## IPCW metrics, and reports calibration and risk-stratified survival.
##
## Run from the package root:  source("paper/application-cml.R")
## Output: paper/results-application.csv,
##         paper/figure-cml-calibration.pdf, paper/figure-cml-km.pdf,
##         paper/figure-cml-trajectories.pdf

source("paper/R-common.R")

data(cml_long); data(cml_event)
LANDMARK <- 6
HORIZONS <- c(6, 12, 24)
K_FOLDS  <- 5
BART_ARGS <- list(grid_by = 3, ntree = 50, ndpost = 500, nskip = 250)
set.seed(2026)

ids_all <- cml_event$patient_id
folds <- sample(rep_len(seq_len(K_FOLDS), length(ids_all)))

## ---- cross-validated out-of-fold predictions ------------------------------

oof <- list()          # pooled out-of-fold predictions per model
for (k in seq_len(K_FOLDS)) {
  te_ids <- ids_all[folds == k]
  tr_ids <- ids_all[folds != k]
  tr_long  <- cml_long[cml_long$patient_id %in% tr_ids, ]
  tr_event <- cml_event[cml_event$patient_id %in% tr_ids, ]
  te_long  <- cml_long[cml_long$patient_id %in% te_ids, ]
  te_event <- cml_event[cml_event$patient_id %in% te_ids, ]

  fit <- do.call(uddbart, c(list(long = tr_long, event = tr_event,
                                 seed = k), BART_ARGS))
  p_u <- pred_uddbart(fit, te_long, te_event, LANDMARK, HORIZONS)
  p_c <- pred_cox(tr_long, tr_event, te_long, te_event, LANDMARK, HORIZONS)
  p_g <- pred_glm(tr_long, tr_event, te_long, te_event, LANDMARK, HORIZONS,
                  BART_ARGS$grid_by)
  oof[["U-DDBART-IC"]] <- rbind(oof[["U-DDBART-IC"]], p_u)
  oof[["Cox-landmark"]] <- rbind(oof[["Cox-landmark"]], p_c)
  oof[["Discrete-GLM"]] <- rbind(oof[["Discrete-GLM"]], p_g)
  message("fold ", k, " done")
}

## ---- scored performance ----------------------------------------------------

res <- do.call(rbind, lapply(names(oof), function(m) {
  bs <- brier_score(oof[[m]], cml_event)
  au <- auc_td(oof[[m]], cml_event)
  data.frame(model = m, horizon = bs$horizon, brier = bs$brier,
             auc = au$auc, ibs = attr(bs, "IBS"))
}))
utils::write.csv(res, "paper/results-application.csv", row.names = FALSE)
message("Wrote paper/results-application.csv")
print(res, digits = 3)

## ---- calibration figure (U-DDBART-IC, 24-month horizon) -------------------

calib <- calibration_table(oof[["U-DDBART-IC"]], cml_event, horizon = 24,
                           groups = 4)
grDevices::pdf("paper/figure-cml-calibration.pdf", width = 5, height = 5)
plot(calib$pred_mean, calib$obs_rate, xlim = c(0, 1), ylim = c(0, 1),
     pch = 19, cex = 1.3, xlab = "Predicted 24-month MR4.5 risk",
     ylab = "Observed (IPCW) event rate",
     main = "Calibration, landmark 6 months")
graphics::abline(0, 1, lty = 2)
grDevices::dev.off()

## ---- risk-stratified survival (Kaplan-Meier by predicted tertile) ---------

if (has_survival) {
  p24 <- oof[["U-DDBART-IC"]][oof[["U-DDBART-IC"]]$horizon == 24, ]
  obs <- obs_time_of(cml_event)
  km <- merge(p24, data.frame(patient_id = cml_event$patient_id,
              time = obs, status = cml_event$delta), by = "patient_id")
  km <- km[km$time > LANDMARK, ]
  km$grp <- cut(km$risk, stats::quantile(km$risk, c(0, 1/3, 2/3, 1)),
                labels = c("low", "medium", "high"), include.lowest = TRUE)
  sf <- survival::survfit(
    survival::Surv(time - LANDMARK, status) ~ grp, data = km)
  grDevices::pdf("paper/figure-cml-km.pdf", width = 5.5, height = 5)
  plot(sf, col = c("forestgreen", "goldenrod", "firebrick"), lwd = 2,
       xlab = "Months since landmark (6)", ylab = "MR4.5-free probability",
       main = "Outcome by predicted-risk tertile")
  graphics::legend("topright", lty = 1, lwd = 2,
    col = c("forestgreen", "goldenrod", "firebrick"),
    legend = c("low risk", "medium risk", "high risk"), bty = "n")
  grDevices::dev.off()
}

## ---- example dynamic-risk trajectories ------------------------------------

fit_full <- do.call(uddbart, c(list(long = cml_long, event = cml_event,
                                    seed = 1), BART_ARGS))
ex_ids <- head(cml_event$patient_id[cml_event$delta == 1], 3)
nd <- data.frame(patient_id = ex_ids, landmark = LANDMARK)
curve <- predict(fit_full, cml_long, nd, horizon = seq(3, 36, by = 3))
grDevices::pdf("paper/figure-cml-trajectories.pdf", width = 6, height = 4.5)
plot(fit_full, curve, what = "risk")
grDevices::dev.off()
message("Wrote application figures.")
