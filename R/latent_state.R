#' Construct the latent molecular-response state
#'
#' Builds the engineered latent-state feature matrix \eqn{Z_{ik}} used by the
#' BART hazard. For each row of a prepared interval risk set, the biomarker
#' history available at the start of the interval (\code{t_start}, i.e.
#' \eqn{a_{k-1}}) is summarised into the nine features of the
#' U-DDBART-IC version 0.1 latent state:
#' current biomarker \eqn{X^{(cur)}}, baseline \eqn{X^{(base)}}, previous
#' \eqn{X^{(prev)}}, last visit gap \eqn{\Delta t}, \code{slope},
#' cumulative \code{decline}, \code{best} response, treatment duration
#' \code{treattime}, and number of visits \code{nvisit}.
#'
#' @param long Long-format biomarker data, one row per patient-visit.
#' @param risk A prepared interval risk set (from
#'   [prepare_uddbart_data()]); must contain the id column and `t_start`.
#' @param id Name of the patient identifier column (in both `long` and `risk`).
#' @param time Name of the visit-time column in `long`.
#' @param marker Name of the biomarker column in `long` (e.g. log10 BCR-ABL).
#'
#' @return A numeric matrix with one row per row of `risk` and nine named
#'   columns: `x_cur`, `x_base`, `x_prev`, `dt`, `slope`, `decline`, `best`,
#'   `treattime`, `nvisit`.
#'
#' @details The history for interval \eqn{(a_{k-1}, a_k]} is all visits with
#'   \eqn{t_{ij} \le a_{k-1}}, so the latent state uses only information
#'   available at the start of the interval. This makes the same feature
#'   construction valid for dynamic prediction, where future biomarkers are
#'   unknown.
#'
#' @seealso [prepare_uddbart_data()], [fit_bart_hazard()]
#' @export
#' @examples
#' sim <- simulate_uddbart_data(n = 30, seed = 1)
#' prep <- prepare_uddbart_data(sim$long, sim$event)
#' Z <- construct_latent_state(sim$long, prep$risk)
#' head(Z)
construct_latent_state <- function(long, risk,
                                   id = "patient_id",
                                   time = "t_months",
                                   marker = "log_mrd") {
  .require_cols(long, c(id, time, marker), "long")
  .require_cols(risk, c(id, "t_start"), "risk")

  lo <- long[order(long[[id]], long[[time]]), , drop = FALSE]
  by_id <- split(seq_len(nrow(lo)), lo[[id]])

  n <- nrow(risk)
  Z <- matrix(0, nrow = n, ncol = 9,
              dimnames = list(NULL,
                c("x_cur", "x_base", "x_prev", "dt", "slope",
                  "decline", "best", "treattime", "nvisit")))
  for (r in seq_len(n)) {
    pid <- as.character(risk[[id]][r])
    rows <- by_id[[pid]]
    ref <- risk$t_start[r]
    if (is.null(rows)) {
      Z[r, ] <- c(0, 0, 0, 0, 0, 0, 0, ref, 0)
      next
    }
    Z[r, ] <- .latent_features(lo[[time]][rows], lo[[marker]][rows], ref)
  }
  Z
}

## Per-history feature vector. `times`, `values` are a single patient's visits
## (any order); `ref_time` is the conditioning time (interval start).
.latent_features <- function(times, values, ref_time) {
  eps <- sqrt(.Machine$double.eps)
  ord <- order(times)
  times <- times[ord]; values <- values[ord]
  keep <- times <= ref_time + eps

  if (!any(keep)) {
    base <- values[1]
    return(c(x_cur = base, x_base = base, x_prev = base, dt = 0,
             slope = 0, decline = 0, best = base,
             treattime = ref_time, nvisit = 0))
  }
  tt <- times[keep]; vv <- values[keep]; k <- length(vv)
  x_cur <- vv[k]
  x_base <- vv[1]
  x_prev <- if (k >= 2) vv[k - 1] else vv[k]
  dt <- if (k >= 2) tt[k] - tt[k - 1] else 0
  slope <- if (k >= 2 && dt > 0) (x_cur - x_prev) / dt else 0
  decline <- x_base - x_cur
  best <- min(vv)
  c(x_cur = x_cur, x_base = x_base, x_prev = x_prev, dt = dt,
    slope = slope, decline = decline, best = best,
    treattime = ref_time, nvisit = k)
}
