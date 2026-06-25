#' Discrete-time survival from interval hazards
#'
#' Accumulates the discrete-time survival function
#' \eqn{S_i(a_k) = \prod_{\ell \le k} (1 - \lambda_{i\ell})} from per-interval
#' hazards, per patient, respecting interval order.
#'
#' @param hazard Either a numeric vector of length `nrow(risk)` (posterior-mean
#'   hazards) or a numeric matrix of posterior draws with `nrow(risk)` columns
#'   (one column per at-risk interval, rows = MCMC draws).
#' @param risk A risk set (from [prepare_uddbart_data()]) with the id column,
#'   `interval` and `t_end`, aligned row-for-row to `hazard`.
#' @param id Name of the patient identifier column.
#' @param level Width of the equal-tailed credible interval for the tidy
#'   summary (used only when `hazard` is a matrix of draws).
#'
#' @return A list with:
#'   \describe{
#'     \item{`surv_draws`}{matrix (draws x intervals) of \eqn{S_i(a_k)} aligned
#'       to the rows of `risk` (a single-row matrix if `hazard` is a vector).}
#'     \item{`summary`}{a tidy data frame with the id, `interval`, `t_end`,
#'       `hazard`, `surv` (posterior mean), and, for draws, `surv_lower` /
#'       `surv_upper`.}
#'   }
#' @seealso [fit_bart_hazard()], [interval_survival_likelihood()]
#' @export
#' @examples
#' sim <- simulate_uddbart_data(n = 20, seed = 1)
#' prep <- prepare_uddbart_data(sim$long, sim$event)
#' ## toy hazards for illustration
#' h <- rep(0.1, nrow(prep$risk))
#' S <- compute_survival_from_hazard(h, prep$risk)
#' head(S$summary)
compute_survival_from_hazard <- function(hazard, risk,
                                         id = "patient_id", level = 0.95) {
  .require_cols(risk, c(id, "interval", "t_end"), "risk")
  H <- if (is.matrix(hazard)) hazard else matrix(hazard, nrow = 1)
  if (ncol(H) != nrow(risk)) {
    .stop("`hazard` must have nrow(risk) columns (or be a length-nrow(risk) ",
          "vector).")
  }

  S <- matrix(NA_real_, nrow = nrow(H), ncol = ncol(H))
  by_id <- split(seq_len(nrow(risk)), risk[[id]])
  for (idx in by_id) {
    idx <- idx[order(risk$interval[idx])]
    ## cumulative product across each patient interval set, draw by draw.
    ## Build the result with an explicit (draws x intervals) shape so the
    ## single-interval case (e.g. an early responder) is handled correctly
    ## rather than relying on apply()/t() simplification.
    surv <- matrix(NA_real_, nrow = nrow(H), ncol = length(idx))
    run <- rep(1, nrow(H))
    for (j in seq_along(idx)) {
      run <- run * (1 - H[, idx[j]])
      surv[, j] <- run
    }
    S[, idx] <- surv
  }

  haz_mean <- colMeans(H)
  surv_mean <- colMeans(S)
  summ <- data.frame(
    risk[[id]], risk$interval, risk$t_end, haz_mean, surv_mean,
    stringsAsFactors = FALSE
  )
  names(summ) <- c(id, "interval", "t_end", "hazard", "surv")
  if (nrow(H) > 1L) {
    a <- (1 - level) / 2
    ql <- apply(S, 2, stats::quantile, probs = a, names = FALSE)
    qu <- apply(S, 2, stats::quantile, probs = 1 - a, names = FALSE)
    summ$surv_lower <- ql
    summ$surv_upper <- qu
  }
  list(surv_draws = S, summary = summ)
}
