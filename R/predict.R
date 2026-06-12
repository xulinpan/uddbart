#' Dynamic landmark risk prediction from a U-DDBART-IC fit
#'
#' Computes the dynamic prediction target
#' \deqn{\pi_i(t, \tau) = P(T_i \le t + \tau \mid T_i > t, \mathcal{H}_i(t))
#'       = 1 - \frac{S_i(t + \tau)}{S_i(t)},}
#' conditional on each patient's biomarker history up to a landmark time \eqn{t}.
#'
#' @param object A fitted [uddbart()] model.
#' @param long Long-format biomarker data for the patients to predict (same
#'   columns as used in fitting). Histories are taken up to the landmark.
#' @param newdata A data frame with one row per prediction, containing the
#'   patient id column and a landmark-time column.
#' @param horizon Numeric vector of prediction horizons \eqn{\tau}. The risk of
#'   an event by \eqn{t + \tau} is returned for each.
#' @param landmark Name of the landmark-time column in `newdata`.
#' @param level Width of the equal-tailed posterior credible interval.
#' @param ... Unused; for S3 compatibility.
#'
#' @return A data frame with one row per (prediction, horizon): the patient id,
#'   `landmark`, `horizon`, `risk` (posterior-mean \eqn{\pi_i(t,\tau)}),
#'   `risk_lower`, `risk_upper`, and `survival` (\eqn{1 - \mathrm{risk}}).
#'
#' @details The latent state for grid interval \eqn{(a_{k-1}, a_k]} is built
#'   from the history up to \eqn{\min(a_{k-1}, t)}, freezing the biomarker
#'   trajectory at the landmark for future intervals (no biomarkers are assumed
#'   after \eqn{t}). Survival is accumulated from the posterior hazard draws and
#'   the ratio \eqn{S(t+\tau)/S(t)} is formed draw by draw, so the reported
#'   credible interval carries full posterior uncertainty.
#'
#' @seealso [uddbart()]
#' @method predict uddbart
#' @export
#' @examples
#' \donttest{
#' sim <- simulate_uddbart_data(n = 40, seed = 1)
#' fit <- uddbart(sim$long, sim$event, grid_by = 3,
#'                ntree = 20, ndpost = 50, nskip = 25, seed = 1)
#' nd <- data.frame(patient_id = sim$event$patient_id[1:3], landmark = 12)
#' predict(fit, sim$long, nd, horizon = c(6, 12, 24))
#' }
predict.uddbart <- function(object, long, newdata, horizon,
                            landmark = "landmark", level = 0.95, ...) {
  id <- object$cols$id
  .require_cols(newdata, c(id, landmark), "newdata")
  .require_cols(long, c(id, object$cols$time, object$cols$marker), "long")
  horizon <- sort(unique(as.numeric(horizon)))
  if (any(horizon <= 0)) .stop("`horizon` values must be positive.")

  ## Local grid covering every landmark + horizon.
  by <- if (length(object$grid) >= 2L) min(diff(object$grid)) else 3
  need <- max(newdata[[landmark]]) + max(horizon)
  g <- object$grid
  if (max(g) < need) g <- c(g, seq(max(g) + by, need + by, by = by))
  a_lo <- g[-length(g)]
  a_hi <- g[-1L]
  Kl <- length(a_hi)
  eps <- sqrt(.Machine$double.eps)

  lo <- long[order(long[[id]], long[[object$cols$time]]), , drop = FALSE]
  by_id <- split(seq_len(nrow(lo)), lo[[id]])
  tcol <- object$cols$time; mcol <- object$cols$marker

  ## Build a stacked test design: for each prediction row, Kl grid rows.
  nL <- nrow(newdata)
  blocks <- vector("list", nL)
  for (r in seq_len(nL)) {
    pid <- as.character(newdata[[id]][r])
    t_lm <- newdata[[landmark]][r]
    rows <- by_id[[pid]]
    if (is.null(rows)) {
      .stop("patient ", pid, " in newdata has no rows in long; ",
            "biomarker history is required to predict.")
    }
    tt <- lo[[tcol]][rows]
    vv <- lo[[mcol]][rows]
    Z <- matrix(0, nrow = Kl, ncol = 9)
    for (k in seq_len(Kl)) {
      ref <- min(a_lo[k], t_lm)
      Z[k, ] <- .latent_features(tt, vv, ref)
    }
    blocks[[r]] <- cbind(Z, a_k = a_hi)
  }
  Xbig <- do.call(rbind, blocks)
  colnames(Xbig) <- object$hazard$xnames

  H <- .lbart_prob_predict(object$hazard$bart, Xbig)   # ndpost x (nL*Kl)
  ndp <- nrow(H)

  out <- vector("list", nL)
  for (r in seq_len(nL)) {
    cols <- ((r - 1L) * Kl + 1L):(r * Kl)
    Hr <- H[, cols, drop = FALSE]                       # ndpost x Kl
    Sr <- t(apply(1 - Hr, 1, cumprod))                  # ndpost x Kl
    if (ndp == 1L) Sr <- matrix(Sr, nrow = 1)
    t_lm <- newdata[[landmark]][r]

    k_t <- sum(a_hi <= t_lm + eps)
    St <- if (k_t >= 1L) Sr[, k_t] else rep(1, ndp)

    rows_h <- lapply(horizon, function(w) {
      k_tw <- sum(a_hi <= t_lm + w + eps)
      Stw <- if (k_tw >= 1L) Sr[, k_tw] else rep(1, ndp)
      pi_draws <- pmin(pmax(1 - Stw / St, 0), 1)
      ps <- .post_summary(pi_draws, level = level)
      data.frame(landmark = t_lm, horizon = w,
                 risk = ps[["mean"]], risk_lower = ps[["lower"]],
                 risk_upper = ps[["upper"]], survival = 1 - ps[["mean"]],
                 stringsAsFactors = FALSE)
    })
    df <- do.call(rbind, rows_h)
    df[[id]] <- newdata[[id]][r]
    out[[r]] <- df[, c(id, setdiff(names(df), id))]
  }
  res <- do.call(rbind, out)
  names(res)[names(res) == "landmark"] <- landmark
  rownames(res) <- NULL
  res
}
