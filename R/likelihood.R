#' Interval-censored survival (log-)likelihood
#'
#' Evaluates the U-DDBART-IC interval-censored likelihood contributions
#' \deqn{\mathcal{L}_i = [S_i(L_i) - S_i(R_i)]^{\delta_i}\,
#'                       [S_i(C_i)]^{1-\delta_i}}
#' given a per-patient discrete-time survival function. Survival is treated as a
#' right-continuous grouped step function that changes only at the grid points,
#' evaluated by last-value-carried-forward.
#'
#' @param surv_summary The `summary` data frame from
#'   [compute_survival_from_hazard()] (columns: id, `t_end`, `surv`), giving each
#'   patient's survival at their grid endpoints.
#' @param event Per-patient endpoints with the id column and `L`, `R`, `C`,
#'   `delta` (as produced in the `event` element of [prepare_uddbart_data()]).
#' @param id Name of the patient identifier column.
#' @param eps Lower clamp applied to each likelihood contribution before taking
#'   logs, to avoid \eqn{\log 0}.
#'
#' @return A list with `per_patient` (a data frame with the id, `lik` and
#'   `loglik`) and `loglik` (the total observed-data log-likelihood). The
#'   plug-in survival in `surv_summary` (posterior mean) is used.
#' @seealso [compute_survival_from_hazard()], [uddbart()]
#' @export
#' @examples
#' sim <- simulate_uddbart_data(n = 20, seed = 1)
#' prep <- prepare_uddbart_data(sim$long, sim$event)
#' S <- compute_survival_from_hazard(rep(0.1, nrow(prep$risk)), prep$risk)
#' ll <- interval_survival_likelihood(S$summary, prep$event)
#' ll$loglik
interval_survival_likelihood <- function(surv_summary, event,
                                         id = "patient_id", eps = 1e-12) {
  .require_cols(surv_summary, c(id, "t_end", "surv"), "surv_summary")
  .require_cols(event, c(id, "L", "R", "C", "delta"), "event")

  by_id <- split(surv_summary, surv_summary[[id]])
  ids <- event[[id]]
  lik <- numeric(length(ids))

  for (i in seq_along(ids)) {
    s <- by_id[[as.character(ids[i])]]
    if (is.null(s)) { lik[i] <- eps; next }
    s <- s[order(s$t_end), ]
    grid <- c(0, s$t_end)
    Sv <- c(1, s$surv)
    SL <- .step_survival_at(grid, Sv, event$L[i])
    SR <- .step_survival_at(grid, Sv, event$R[i])
    SC <- .step_survival_at(grid, Sv, event$C[i])
    li <- if (event$delta[i] == 1L) SL - SR else SC
    lik[i] <- max(li, eps)
  }

  per <- data.frame(ids, lik, log(lik), stringsAsFactors = FALSE)
  names(per) <- c(id, "lik", "loglik")
  list(per_patient = per, loglik = sum(per$loglik))
}
