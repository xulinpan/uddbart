## Shared helpers for the uddbart simulation and application scripts.
## Loaded with: source("paper/R-common.R")

suppressPackageStartupMessages({
  library(uddbart)
  has_survival <- requireNamespace("survival", quietly = TRUE)
})

## Fail fast if an out-of-date 'uddbart' is loaded. The evaluation functions
## post-date earlier installs; without this guard a stale package silently
## yields all-NA scores (score_pred() swallows the missing-function error).
local({
  need <- c("uddbart", "prepare_uddbart_data", "construct_latent_state",
            "brier_score", "auc_td", "calibration_table")
  miss <- need[!vapply(need, exists, logical(1), mode = "function")]
  if (length(miss)) {
    stop("Out-of-date 'uddbart': missing ", paste(miss, collapse = ", "),
         ".\nReload the current source from the package root, then re-run:\n",
         "  devtools::install('.')   # then restart R\n",
         "  # or, without installing:  devtools::load_all('.')",
         call. = FALSE)
  }
})

## Resolve the observed time per subject (R for events, C for censored).
obs_time_of <- function(event) ifelse(event$delta == 1, event$R, event$C)

## Engineered latent state for a set of ids at one landmark time.
latent_at <- function(long, ids, landmark, id = "patient_id") {
  risk_lm <- data.frame(t_start = rep(landmark, length(ids)),
                        stringsAsFactors = FALSE)
  risk_lm[[id]] <- ids
  construct_latent_state(long, risk_lm, id = id)
}

## ----- competing dynamic-prediction models --------------------------------
## All return a prediction data frame: patient_id, landmark, horizon, risk.

## U-DDBART-IC.
pred_uddbart <- function(fit, test_long, test_event, landmark, horizons,
                         id = "patient_id") {
  ids <- test_event[[id]][obs_time_of(test_event) > landmark]
  if (!length(ids)) return(NULL)
  nd <- data.frame(landmark = rep(landmark, length(ids)))
  nd[[id]] <- ids
  predict(fit, test_long, nd, horizon = horizons, landmark = "landmark")
}

## Landmark Cox using the same engineered latent state (continuous baseline).
pred_cox <- function(train_long, train_event, test_long, test_event,
                     landmark, horizons, id = "patient_id") {
  if (!has_survival) return(NULL)
  otr <- obs_time_of(train_event); atr <- otr > landmark
  ids_tr <- train_event[[id]][atr]
  Ztr <- latent_at(train_long, ids_tr, landmark, id)
  dtr <- data.frame(time = otr[atr] - landmark,
                    status = train_event$delta[atr], Ztr)
  keep <- names(which(vapply(dtr[, -(1:2), drop = FALSE],
                             function(z) stats::sd(z) > 0, logical(1))))
  form <- stats::as.formula(paste("survival::Surv(time, status) ~",
                                  paste(keep, collapse = " + ")))
  cox <- survival::coxph(form, data = dtr)

  ote <- obs_time_of(test_event); ate <- ote > landmark
  ids_te <- test_event[[id]][ate]
  Zte <- as.data.frame(latent_at(test_long, ids_te, landmark, id))
  sf <- survival::survfit(cox, newdata = Zte)
  ss <- summary(sf, times = horizons, extend = TRUE)$surv
  ss <- matrix(ss, nrow = length(horizons))
  do.call(rbind, lapply(seq_along(horizons), function(k) {
    d <- data.frame(landmark = landmark, horizon = horizons[k],
                    risk = 1 - ss[k, ])
    d[[id]] <- ids_te
    d
  }))
}

## Discrete-time logistic-GLM hazard with the same latent state and grid.
pred_glm <- function(train_long, train_event, test_long, test_event,
                     landmark, horizons, grid_by = 3, id = "patient_id") {
  prep <- prepare_uddbart_data(train_long, train_event, grid_by = grid_by,
                               id = id)
  Ztr <- construct_latent_state(train_long, prep$risk, id = id)
  dtr <- data.frame(y = prep$risk$y, a_k = prep$risk$t_end, Ztr)
  ## 'treattime' (interval start a_{k-1}) is near-collinear with the grid-time
  ## input a_k (interval end), which destabilises the linear logistic hazard
  ## and can collapse its predictions to a constant; drop it for the GLM only.
  ## (The tree ensemble and Cox model are unaffected and keep all features.)
  dtr$treattime <- NULL
  glm_fit <- stats::glm(y ~ ., data = dtr, family = stats::binomial())

  ote <- obs_time_of(test_event); ate <- ote > landmark
  ids_te <- test_event[[id]][ate]
  hz_pred <- function(Zmat) {
    nd <- as.data.frame(Zmat)
    stats::predict(glm_fit, newdata = nd, type = "response")
  }
  grid_predict(hz_pred, test_long, ids_te, landmark, horizons,
               prep$grid, grid_by, id)
}

## Accumulate discrete-time survival for an arbitrary hazard predictor that
## maps a (rows x [9 latent + a_k]) design to a hazard vector. The latent state
## is frozen at the landmark for intervals beyond it (no future biomarkers).
grid_predict <- function(hz_pred, long, ids, landmark, horizons, grid,
                         grid_by, id = "patient_id") {
  by <- if (length(grid) >= 2) min(diff(grid)) else grid_by
  need <- landmark + max(horizons)
  g <- grid
  if (max(g) < need) g <- c(g, seq(max(g) + by, need + by, by = by))
  a_lo <- g[-length(g)]; a_hi <- g[-1L]; Kl <- length(a_hi)
  eps <- sqrt(.Machine$double.eps)

  lo <- long[order(long[[id]], long[["t_months"]]), , drop = FALSE]
  by_id <- split(seq_len(nrow(lo)), lo[[id]])

  out <- vector("list", length(ids))
  for (r in seq_along(ids)) {
    rows <- by_id[[as.character(ids[r])]]
    tt <- lo[["t_months"]][rows]; vv <- lo[["log_mrd"]][rows]
    Z <- matrix(0, nrow = Kl, ncol = 9)
    for (k in seq_len(Kl)) {
      ref <- min(a_lo[k], landmark)
      Z[k, ] <- uddbart:::.latent_features(tt, vv, ref)
    }
    colnames(Z) <- c("x_cur", "x_base", "x_prev", "dt", "slope",
                     "decline", "best", "treattime", "nvisit")
    haz <- hz_pred(cbind(Z, a_k = a_hi))
    surv <- cumprod(1 - haz)
    k_t <- sum(a_hi <= landmark + eps)
    St <- if (k_t >= 1L) surv[k_t] else 1
    rows_h <- lapply(horizons, function(w) {
      k_tw <- sum(a_hi <= landmark + w + eps)
      Stw <- if (k_tw >= 1L) surv[k_tw] else 1
      data.frame(landmark = landmark, horizon = w,
                 risk = min(max(1 - Stw / St, 0), 1))
    })
    d <- do.call(rbind, rows_h); d[[id]] <- ids[r]
    out[[r]] <- d
  }
  do.call(rbind, out)
}

## Score a prediction frame with the package IPCW metrics; returns a one-row
## data frame of integrated Brier and mean time-dependent AUC.
score_pred <- function(pred, event, model, id = "patient_id") {
  if (is.null(pred) || !nrow(pred)) {
    return(data.frame(model = model, ibs = NA_real_, auc = NA_real_))
  }
  bs <- tryCatch(brier_score(pred, event, id = id), error = function(e) NULL)
  au <- tryCatch(auc_td(pred, event, id = id), error = function(e) NULL)
  data.frame(model = model,
             ibs = if (is.null(bs)) NA_real_ else attr(bs, "IBS"),
             auc = if (is.null(au)) NA_real_ else mean(au$auc, na.rm = TRUE))
}
