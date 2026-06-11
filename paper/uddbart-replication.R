## Replication script for the R Journal article on uddbart.
## Reproduces the simulation study (U-DDBART-IC vs a landmark Cox baseline) and
## the CML application. Writes paper/results-simulation.csv and
## paper/figure-cml-calibration.pdf.
##
## Run from the package root:  source("paper/uddbart-replication.R")
## Requires: uddbart, survival.

suppressPackageStartupMessages({
  library(uddbart)
  stopifnot(requireNamespace("survival", quietly = TRUE))
})

set.seed(2026)
LANDMARK  <- 12
HORIZONS  <- c(6, 12, 24)
N_TRAIN   <- 300
N_TEST    <- 300
N_REP     <- 30                 # increase for tighter Monte Carlo error
BART_ARGS <- list(grid_by = 3, ntree = 50, ndpost = 400, nskip = 200)

## --- helpers ---------------------------------------------------------------

## Engineered latent state at a single landmark for every subject id.
latent_at <- function(long, ids, landmark) {
  risk_lm <- data.frame(patient_id = ids, t_start = landmark,
                        stringsAsFactors = FALSE)
  construct_latent_state(long, risk_lm)
}

## Landmark Cox baseline: same engineered latent state, Cox PH from the
## landmark. Returns a prediction data frame in uddbart's format.
cox_landmark_predict <- function(train_long, train_event,
                                 test_long, test_event, landmark, horizons) {
  obs_tr <- ifelse(train_event$delta == 1, train_event$R, train_event$C)
  at_tr  <- obs_tr > landmark
  ids_tr <- train_event$patient_id[at_tr]
  Ztr    <- latent_at(train_long, ids_tr, landmark)
  dtr    <- data.frame(time = obs_tr[at_tr] - landmark,
                       status = train_event$delta[at_tr], Ztr)
  ## drop zero-variance columns to stabilise the Cox fit
  keep <- vapply(dtr[, -(1:2)], function(z) stats::sd(z) > 0, logical(1))
  covs <- names(keep)[keep]
  form <- stats::as.formula(paste("survival::Surv(time, status) ~",
                                  paste(covs, collapse = " + ")))
  cox  <- survival::coxph(form, data = dtr)

  obs_te <- ifelse(test_event$delta == 1, test_event$R, test_event$C)
  at_te  <- obs_te > landmark
  ids_te <- test_event$patient_id[at_te]
  Zte    <- as.data.frame(latent_at(test_long, ids_te, landmark))
  sf     <- survival::survfit(cox, newdata = Zte)
  ss     <- summary(sf, times = horizons)$surv      # horizons x subjects
  out <- do.call(rbind, lapply(seq_along(horizons), function(k) {
    data.frame(patient_id = ids_te, landmark = landmark,
               horizon = horizons[k], risk = 1 - ss[k, ],
               stringsAsFactors = FALSE)
  }))
  out
}

## --- simulation study ------------------------------------------------------

one_rep <- function(rep_id) {
  tr <- simulate_uddbart_data(n = N_TRAIN, seed = rep_id)
  te <- simulate_uddbart_data(n = N_TEST,  seed = 10000 + rep_id)

  fit <- do.call(uddbart, c(list(long = tr$long, event = tr$event,
                                 seed = rep_id), BART_ARGS))
  obs_te <- ifelse(te$event$delta == 1, te$event$R, te$event$C)
  ids_te <- te$event$patient_id[obs_te > LANDMARK]
  nd <- data.frame(patient_id = ids_te, landmark = LANDMARK)
  pred_u <- predict(fit, te$long, nd, horizon = HORIZONS)
  pred_c <- cox_landmark_predict(tr$long, tr$event, te$long, te$event,
                                 LANDMARK, HORIZONS)

  bu <- brier_score(pred_u, te$event); au <- auc_td(pred_u, te$event)
  bc <- brier_score(pred_c, te$event); ac <- auc_td(pred_c, te$event)
  data.frame(
    rep = rep_id, horizon = HORIZONS,
    brier_uddbart = bu$brier, brier_cox = bc$brier,
    auc_uddbart = au$auc,     auc_cox = ac$auc,
    ibs_uddbart = attr(bu, "IBS"), ibs_cox = attr(bc, "IBS")
  )
}

message("Running ", N_REP, " simulation replicates ...")
sim <- do.call(rbind, lapply(seq_len(N_REP), one_rep))

agg <- function(x) c(mean = mean(x), se = stats::sd(x) / sqrt(length(x)))
summary_tab <- do.call(rbind, lapply(HORIZONS, function(h) {
  s <- sim[sim$horizon == h, ]
  data.frame(
    horizon = h,
    brier_uddbart = agg(s$brier_uddbart)[["mean"]],
    brier_uddbart_se = agg(s$brier_uddbart)[["se"]],
    brier_cox = agg(s$brier_cox)[["mean"]],
    brier_cox_se = agg(s$brier_cox)[["se"]],
    auc_uddbart = agg(s$auc_uddbart)[["mean"]],
    auc_cox = agg(s$auc_cox)[["mean"]]
  )
}))
utils::write.csv(summary_tab, "paper/results-simulation.csv", row.names = FALSE)
message("Wrote paper/results-simulation.csv")
print(summary_tab, digits = 3)

## --- CML application -------------------------------------------------------

data(cml_long); data(cml_event)
cml_fit <- do.call(uddbart, c(list(long = cml_long, event = cml_event,
                                   seed = 1), BART_ARGS))
obs <- ifelse(cml_event$delta == 1, cml_event$R, cml_event$C)
ids <- cml_event$patient_id[obs > 6]
nd  <- data.frame(patient_id = ids, landmark = 6)
pred_cml <- predict(cml_fit, cml_long, nd, horizon = c(6, 12, 24))

cat("\nCML application (landmark 6 months):\n")
print(brier_score(pred_cml, cml_event))
print(auc_td(pred_cml, cml_event))
calib <- calibration_table(pred_cml, cml_event, horizon = 24, groups = 4)
print(calib)

grDevices::pdf("paper/figure-cml-calibration.pdf", width = 5, height = 5)
plot(calib$pred_mean, calib$obs_rate, xlim = c(0, 1), ylim = c(0, 1),
     pch = 19, xlab = "Predicted risk", ylab = "Observed event rate (IPCW)",
     main = "CML calibration at 24 months (landmark 6)")
graphics::abline(0, 1, lty = 2)
grDevices::dev.off()
message("Wrote paper/figure-cml-calibration.pdf")
