## Predictive-performance evaluation for landmark dynamic predictions.
## All metrics take a prediction data frame (as returned by predict.uddbart)
## together with the observed interval-censored outcomes, so they can be used
## and unit-tested independently of model fitting.

## Kaplan-Meier step estimator of S(s) = P(time > s) for the "event" coded by
## `event` (1 = event). Returns a function evaluable at arbitrary times.
.km_step <- function(time, event) {
  o <- order(time)
  time <- time[o]; event <- event[o]
  ut <- sort(unique(time[event == 1]))
  S <- numeric(length(ut))
  surv <- 1
  for (k in seq_along(ut)) {
    t_k <- ut[k]
    n_risk <- sum(time >= t_k - .Machine$double.eps^0.5)
    d_k <- sum(time == t_k & event == 1)
    if (n_risk > 0) surv <- surv * (1 - d_k / n_risk)
    S[k] <- surv
  }
  function(s) {
    vapply(s, function(x) {
      idx <- which(ut <= x + .Machine$double.eps^0.5)
      if (!length(idx)) 1 else S[max(idx)]
    }, numeric(1))
  }
}

## Extract, from a prediction data frame, the single landmark and a wide
## (subject x horizon) risk layout aligned to `event`.
.eval_setup <- function(pred, event, id, landmark_col) {
  .require_cols(pred, c(id, landmark_col, "horizon", "risk"), "pred")
  .require_cols(event, c(id, "R", "C", "delta"), "event")
  lm <- unique(pred[[landmark_col]])
  if (length(lm) != 1L) {
    .stop("evaluation expects a single landmark time in `pred`; found ",
          length(lm), ".")
  }
  obs <- ifelse(event$delta == 1L, event$R, event$C)
  truth <- data.frame(id = event[[id]], T = obs,
                      d = as.integer(event$delta), stringsAsFactors = FALSE)
  ## keep only subjects at risk at the landmark and present in pred
  truth <- truth[truth$T > lm + .Machine$double.eps^0.5, , drop = FALSE]
  truth <- truth[truth$id %in% pred[[id]], , drop = FALSE]
  if (!nrow(truth)) .stop("no at-risk subjects shared between pred and event.")
  list(landmark = lm, truth = truth, horizons = sort(unique(pred$horizon)))
}

#' Inverse-probability-of-censoring-weighted Brier score
#'
#' Computes the time-dependent Brier score (and integrated Brier score) for
#' landmark dynamic predictions, using inverse-probability-of-censoring
#' weighting (IPCW) to account for right censoring (Graf et al., 1999).
#'
#' @param pred A prediction data frame from [predict.uddbart()] containing the
#'   id column, the landmark column, `horizon` and `risk`. All rows must share a
#'   single landmark time.
#' @param event Observed outcomes with the id column and `R`, `C`, `delta`
#'   (as in the `event` element of [prepare_uddbart_data()]); the evaluation
#'   time is \eqn{R} for events and \eqn{C} for censored subjects.
#' @param id Name of the patient identifier column.
#' @param landmark_col Name of the landmark column in `pred`.
#' @param ipcw Logical; apply IPCW (`TRUE`) or the unweighted Brier score.
#' @param eps_G Lower clamp on the censoring-survival weights for numerical
#'   stability.
#'
#' @return A data frame with one row per horizon: `landmark`, `horizon`,
#'   `brier`, `n` (subjects at risk) and `n_events` (events within the
#'   horizon). The attribute `"IBS"` holds the integrated Brier score
#'   (trapezoidal average over the horizons).
#' @references Graf, E., Schmoor, C., Sauerbrei, W. and Schumacher, M. (1999).
#'   Assessment and comparison of prognostic classification schemes for survival
#'   data. \emph{Statistics in Medicine} 18, 2529-2545.
#' @seealso [auc_td()], [calibration_table()], [predict.uddbart()]
#' @export
#' @examples
#' pred <- data.frame(patient_id = c("a", "b", "c"), landmark = 0,
#'                    horizon = 12, risk = c(0.9, 0.2, 0.1))
#' event <- data.frame(patient_id = c("a", "b", "c"),
#'                     R = c(6, 20, 30), C = c(6, 20, 30), delta = c(1, 1, 0))
#' brier_score(pred, event)
brier_score <- function(pred, event, id = "patient_id",
                        landmark_col = "landmark", ipcw = TRUE,
                        eps_G = 1e-3) {
  s <- .eval_setup(pred, event, id, landmark_col)
  Gfun <- .km_step(s$truth$T, 1L - s$truth$d)     # censoring distribution
  Ghat <- function(x) pmax(Gfun(x), eps_G)

  rows <- lapply(s$horizons, function(h) {
    u <- s$landmark + h
    sub <- pred[pred$horizon == h, , drop = FALSE]
    pi <- sub$risk[match(s$truth$id, sub[[id]])]
    surv_pred <- 1 - pi
    contrib <- numeric(nrow(s$truth))
    nev <- 0L
    for (i in seq_len(nrow(s$truth))) {
      Ti <- s$truth$T[i]; di <- s$truth$d[i]
      if (Ti <= u && di == 1L) {
        w <- if (ipcw) 1 / Ghat(Ti) else 1
        contrib[i] <- w * (surv_pred[i] - 0)^2
        nev <- nev + 1L
      } else if (Ti > u) {
        w <- if (ipcw) 1 / Ghat(u) else 1
        contrib[i] <- w * (surv_pred[i] - 1)^2
      } else {
        contrib[i] <- 0                            # censored before u
      }
    }
    data.frame(landmark = s$landmark, horizon = h,
               brier = mean(contrib), n = nrow(s$truth), n_events = nev)
  })
  out <- do.call(rbind, rows)
  if (nrow(out) > 1L) {
    attr(out, "IBS") <- .trapz(out$horizon, out$brier) /
      (max(out$horizon) - min(out$horizon))
  } else {
    attr(out, "IBS") <- out$brier
  }
  out
}

#' Time-dependent (cumulative/dynamic) AUC
#'
#' IPCW estimator of the cumulative/dynamic time-dependent AUC for landmark
#' dynamic predictions: among subjects at risk at the landmark, cases are those
#' with an event within the horizon and controls are those event-free beyond it.
#'
#' @inheritParams brier_score
#' @return A data frame with `landmark`, `horizon`, `auc`, `n_cases` and
#'   `n_controls`.
#' @seealso [brier_score()], [calibration_table()]
#' @export
#' @examples
#' pred <- data.frame(patient_id = c("a", "b", "c"), landmark = 0,
#'                    horizon = 12, risk = c(0.9, 0.2, 0.1))
#' event <- data.frame(patient_id = c("a", "b", "c"),
#'                     R = c(6, 20, 30), C = c(6, 20, 30), delta = c(1, 1, 0))
#' auc_td(pred, event)
auc_td <- function(pred, event, id = "patient_id",
                   landmark_col = "landmark", ipcw = TRUE, eps_G = 1e-3) {
  s <- .eval_setup(pred, event, id, landmark_col)
  Gfun <- .km_step(s$truth$T, 1L - s$truth$d)
  Ghat <- function(x) pmax(Gfun(x), eps_G)

  rows <- lapply(s$horizons, function(h) {
    u <- s$landmark + h
    sub <- pred[pred$horizon == h, , drop = FALSE]
    pi <- sub$risk[match(s$truth$id, sub[[id]])]
    is_case <- s$truth$T <= u & s$truth$d == 1L
    is_ctrl <- s$truth$T > u
    wc <- if (ipcw) 1 / Ghat(s$truth$T) else rep(1, nrow(s$truth))
    wk <- if (ipcw) 1 / Ghat(u) else 1
    ci <- which(is_case); kj <- which(is_ctrl)
    if (!length(ci) || !length(kj)) {
      return(data.frame(landmark = s$landmark, horizon = h, auc = NA_real_,
                        n_cases = length(ci), n_controls = length(kj)))
    }
    num <- 0; den <- 0
    for (i in ci) for (j in kj) {
      w <- wc[i] * wk
      num <- num + w * ((pi[i] > pi[j]) + 0.5 * (pi[i] == pi[j]))
      den <- den + w
    }
    data.frame(landmark = s$landmark, horizon = h, auc = num / den,
               n_cases = length(ci), n_controls = length(kj))
  })
  do.call(rbind, rows)
}

#' Calibration table for a landmark prediction
#'
#' Groups subjects into bins of predicted risk and compares the mean predicted
#' risk with the IPCW-estimated observed event probability within the horizon,
#' for a single landmark and horizon.
#'
#' @inheritParams brier_score
#' @param horizon A single horizon at which to calibrate.
#' @param groups Number of equal-count predicted-risk bins.
#' @return A data frame with one row per bin: `bin`, `n`, `pred_mean`
#'   (mean predicted risk) and `obs_rate` (IPCW observed event probability).
#' @seealso [brier_score()], [auc_td()]
#' @export
#' @examples
#' pred <- data.frame(patient_id = letters[1:6], landmark = 0, horizon = 12,
#'                    risk = c(0.9, 0.8, 0.5, 0.4, 0.2, 0.1))
#' event <- data.frame(patient_id = letters[1:6],
#'                     R = c(6, 8, 20, 9, 30, 40), C = c(6, 8, 20, 9, 30, 40),
#'                     delta = c(1, 1, 0, 1, 0, 0))
#' calibration_table(pred, event, horizon = 12, groups = 2)
calibration_table <- function(pred, event, horizon, id = "patient_id",
                              landmark_col = "landmark", groups = 5,
                              eps_G = 1e-3) {
  horizon <- as.numeric(horizon)[1]
  pred <- pred[pred$horizon == horizon, , drop = FALSE]
  s <- .eval_setup(pred, event, id, landmark_col)
  u <- s$landmark + horizon
  Gfun <- .km_step(s$truth$T, 1L - s$truth$d)
  Ghat <- function(x) pmax(Gfun(x), eps_G)

  pi <- pred$risk[match(s$truth$id, pred[[id]])]
  br <- stats::quantile(pi, probs = seq(0, 1, length.out = groups + 1L),
                        names = FALSE, na.rm = TRUE)
  br[1] <- -Inf; br[length(br)] <- Inf
  bin <- cut(pi, breaks = unique(br), labels = FALSE, include.lowest = TRUE)

  do.call(rbind, lapply(sort(unique(bin)), function(b) {
    idx <- which(bin == b)
    Ti <- s$truth$T[idx]; di <- s$truth$d[idx]
    ## IPCW observed event probability within (landmark, u].
    num <- 0; den <- 0
    for (m in seq_along(idx)) {
      if (Ti[m] <= u && di[m] == 1L) {
        w <- 1 / Ghat(Ti[m]); num <- num + w; den <- den + w
      } else if (Ti[m] > u) {
        w <- 1 / Ghat(u); den <- den + w
      }
    }
    data.frame(bin = b, n = length(idx), pred_mean = mean(pi[idx]),
               obs_rate = if (den > 0) num / den else NA_real_)
  }))
}

## Trapezoidal integral of y over x (x increasing).
.trapz <- function(x, y) {
  o <- order(x); x <- x[o]; y <- y[o]
  sum(diff(x) * (y[-1] + y[-length(y)]) / 2)
}
