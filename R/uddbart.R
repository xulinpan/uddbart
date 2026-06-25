#' Fit the unified U-DDBART-IC model
#'
#' End-to-end fit of the U-DDBART-IC pipeline: prepare the interval-censored
#' risk set on a discrete grid ([prepare_uddbart_data()]), build the
#' engineered latent state ([construct_latent_state()]), fit the logit-link BART
#' interval hazard ([fit_bart_hazard()]), accumulate the discrete-time survival
#' ([compute_survival_from_hazard()]) and evaluate the interval-censored
#' likelihood ([interval_survival_likelihood()]).
#'
#' @param long Long-format biomarker data, one row per patient-visit.
#' @param event Patient-level interval-censoring data with the id column and
#'   `L`, `R`, `C`, `delta` (see [prepare_uddbart_data()]).
#' @param id,time,marker Column names for the patient id, visit time and
#'   biomarker in `long`.
#' @param L,R,C,delta Column names of the interval-censoring endpoints and the
#'   event indicator in `event`.
#' @param grid Optional grid from [make_followup_grid()]; built automatically
#'   from `grid_by` if `NULL`.
#' @param grid_by Grid spacing (months) used when `grid` is `NULL`.
#' @param engine Hazard backend. `"bart"` uses optional BART with a glm
#'   fallback; `"vi"` uses the lightweight UDDBART-VI approximation.
#' @param ntree,ndpost,nskip,keepevery,sparse BART hyper-parameters passed to
#'   [fit_bart_hazard()] when `engine = "bart"`.
#' @param vi_prior_sd,vi_max_iter,vi_tol UDDBART-VI controls used when
#'   `engine = "vi"`.
#' @param seed Optional integer seed.
#' @param verbose Logical; print progress.
#'
#' @return An object of class `"uddbart"` containing the fitted `hazard` model,
#'   the `risk` set, the `grid`, the in-sample survival `surv`, the
#'   interval-censored log-likelihood `loglik`, the per-patient `event`
#'   endpoints, the column-name metadata, and the `call`.
#'
#' @seealso [predict.uddbart()], [simulate_uddbart_data()]
#' @export
#' @examples
#' \donttest{
#' sim <- simulate_uddbart_data(n = 40, seed = 1)
#' fit <- uddbart(sim$long, sim$event, grid_by = 3,
#'                ntree = 20, ndpost = 50, nskip = 25, seed = 1)
#' fit
#' }
uddbart <- function(long, event,
                    id = "patient_id", time = "t_months", marker = "log_mrd",
                    L = "L", R = "R", C = "C", delta = "delta",
                    grid = NULL, grid_by = 3,
                    engine = c("bart", "vi"),
                    ntree = 200L, ndpost = 1000L, nskip = 250L,
                    keepevery = 1L, sparse = FALSE,
                    vi_prior_sd = 2.5, vi_max_iter = 100L, vi_tol = 1e-6,
                    seed = NULL, verbose = FALSE) {
  engine <- match.arg(engine)
  .require_cols(long, c(id, time, marker), "long")

  if (verbose) message("uddbart: preparing interval risk set ...")
  prep <- prepare_uddbart_data(long, event, id = id, L = L, R = R, C = C,
                               delta = delta, grid = grid, grid_by = grid_by)

  if (verbose) message("uddbart: constructing latent state ...")
  Z <- construct_latent_state(long, prep$risk, id = id, time = time,
                              marker = marker)

  if (verbose) message("uddbart: fitting logit-link interval hazard ...")
  haz <- if (identical(engine, "vi")) {
    fit_uddbart_vi(Z, prep$risk$t_end, prep$risk$y,
                   prior_sd = vi_prior_sd, max_iter = vi_max_iter,
                   tol = vi_tol, ndraw = ndpost, seed = seed,
                   verbose = verbose)
  } else {
    fit_bart_hazard(Z, prep$risk$t_end, prep$risk$y,
                    ntree = ntree, ndpost = ndpost, nskip = nskip,
                    keepevery = keepevery, sparse = sparse,
                    seed = seed, verbose = verbose)
  }

  H <- .hazard_prob_train(haz)
  surv <- compute_survival_from_hazard(H, prep$risk, id = id)
  ll <- interval_survival_likelihood(surv$summary, prep$event, id = id)

  structure(
    list(
      call = match.call(),
      hazard = haz,
      risk = prep$risk,
      grid = prep$grid,
      event = prep$event,
      surv = surv$summary,
      loglik = ll$loglik,
      cols = list(id = id, time = time, marker = marker,
                  L = L, R = R, C = C, delta = delta),
      n_patients = length(unique(prep$risk[[id]])),
      n_intervals = nrow(prep$risk),
      n_events = sum(prep$risk$y),
      ndpost = nrow(H),
      engine = haz$method
    ),
    class = "uddbart"
  )
}
