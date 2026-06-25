#' Construct a discrete follow-up grid
#'
#' Builds the discrete-time grid \eqn{0 = a_0 < a_1 < \cdots < a_K} on which the
#' interval hazard is defined.
#'
#' @param by Grid spacing (e.g. `3` for quarterly intervals, giving
#'   \eqn{a_k = 3k}).
#' @param max_time The largest grid time \eqn{a_K} (the end of follow-up).
#' @param breaks Optional explicit, increasing vector of grid times beginning at
#'   `0`. If supplied, `by` and `max_time` are ignored.
#'
#' @return A numeric vector of grid breakpoints starting at `0`.
#' @seealso [prepare_uddbart_data()]
#' @export
#' @examples
#' make_followup_grid(by = 3, max_time = 24)
make_followup_grid <- function(by = 3, max_time = 60, breaks = NULL) {
  if (!is.null(breaks)) {
    breaks <- sort(unique(as.numeric(breaks)))
    if (breaks[1] != 0) breaks <- c(0, breaks)
    if (length(breaks) < 2L) .stop("`breaks` must have at least two points.")
    return(breaks)
  }
  if (by <= 0 || max_time <= 0) .stop("`by` and `max_time` must be positive.")
  c(seq(0, max_time, by = by), if (max_time %% by != 0) max_time)
}

#' Prepare interval-censored data for U-DDBART-IC
#'
#' Converts longitudinal biomarker data and patient-level interval-censored
#' event information into the discrete-time interval ("risk set") representation
#' used by [uddbart()]. Each patient contributes one row per grid interval in
#' which they are at risk, with a binary indicator `y` equal to 1 for the
#' interval in which the event is observed.
#'
#' @param long Long-format biomarker data, one row per patient-visit (used only
#'   to determine each patient's id; the biomarker values are summarised later
#'   by [construct_latent_state()]).
#' @param event A patient-level data frame with the id column and the
#'   interval-censoring endpoints. For an observed event the event time lies in
#'   \eqn{(L_i, R_i]} with `delta = 1`; for right censoring the patient is known
#'   event-free up to \eqn{C_i} with `delta = 0`.
#' @param id Name of the patient identifier column.
#' @param L,R Names of the left and right interval-endpoint columns in `event`
#'   (used when `delta == 1`).
#' @param C Name of the right-censoring time column in `event` (used when
#'   `delta == 0`). If `NULL`, `R` is used as the censoring time for
#'   `delta == 0` rows.
#' @param delta Name of the 0/1 event-indicator column in `event`.
#' @param grid A grid from [make_followup_grid()]. If `NULL`, a grid is built
#'   from `grid_by` up to the maximum observed endpoint.
#' @param grid_by Grid spacing used when `grid` is `NULL`.
#'
#' @return A list with elements:
#'   \describe{
#'     \item{`risk`}{the interval risk set: one row per at-risk grid interval
#'       with columns `patient_id` (the id), `interval` (k), `t_start`
#'       (\eqn{a_{k-1}}), `t_end` (\eqn{a_k}) and `y` (event indicator).}
#'     \item{`grid`}{the grid used.}
#'     \item{`event`}{the per-patient endpoints used, with a resolved
#'       `obs_time` (R for events, C for censored).}
#'   }
#'
#' @details A patient is at risk in interval \eqn{(a_{k-1}, a_k]} while
#'   \eqn{a_{k-1} < \mathrm{obs\_time}_i}. For an event patient (`delta = 1`),
#'   `y = 1` in the interval containing \eqn{R_i} (the first grid interval with
#'   \eqn{a_k \ge R_i}) and `y = 0` earlier. Right-censored patients have
#'   `y = 0` throughout. This is the standard discrete-time (grouped) survival
#'   encoding whose Bernoulli factorisation matches the interval-censored
#'   likelihood evaluated on the grid.
#'
#' @seealso [make_followup_grid()], [construct_latent_state()], [uddbart()]
#' @export
#' @examples
#' sim <- simulate_uddbart_data(n = 20, seed = 1)
#' prep <- prepare_uddbart_data(sim$long, sim$event)
#' head(prep$risk)
prepare_uddbart_data <- function(long, event,
                                 id = "patient_id",
                                 L = "L", R = "R", C = "C",
                                 delta = "delta",
                                 grid = NULL, grid_by = 3) {
  .require_cols(event, c(id, R, delta), "event")
  use_C <- !is.null(C) && C %in% names(event)
  use_L <- L %in% names(event)

  ev <- data.frame(id = event[[id]], stringsAsFactors = FALSE)
  ev$L <- if (use_L) event[[L]] else 0
  ev$R <- event[[R]]
  ev$delta <- as.integer(event[[delta]])
  ev$C <- if (use_C) event[[C]] else event[[R]]
  ev$obs_time <- ifelse(ev$delta == 1, ev$R, ev$C)

  if (is.null(grid)) {
    grid <- make_followup_grid(by = grid_by,
                               max_time = max(ev$obs_time, na.rm = TRUE))
  }
  K <- length(grid) - 1L
  a_lo <- grid[-(K + 1L)]
  a_hi <- grid[-1L]
  eps <- sqrt(.Machine$double.eps)

  out <- vector("list", nrow(ev))
  for (i in seq_len(nrow(ev))) {
    obs <- ev$obs_time[i]
    at_risk <- which(a_lo < obs - eps)            # intervals entered before obs
    if (!length(at_risk)) at_risk <- 1L
    y <- integer(length(at_risk))
    if (ev$delta[i] == 1L) {
      ## first interval whose right edge reaches R
      hit <- which(a_hi[at_risk] >= ev$R[i] - eps)
      if (length(hit)) y[hit[1]] <- 1L
    }
    out[[i]] <- data.frame(
      patient_id = ev$id[i],
      interval = at_risk,
      t_start = a_lo[at_risk],
      t_end = a_hi[at_risk],
      y = y,
      stringsAsFactors = FALSE
    )
  }
  risk <- do.call(rbind, out)
  names(risk)[1] <- id
  rownames(risk) <- NULL

  names(ev)[names(ev) == "id"] <- id
  list(risk = risk, grid = grid, event = ev)
}
