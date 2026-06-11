#' Simulate irregular longitudinal biomarkers with interval-censored events
#'
#' Generates synthetic U-DDBART-IC data: each patient has a latent linear
#' log-biomarker trajectory \eqn{X^*_i(t) = b_{0i} + b_{1i} t}, observed with
#' measurement error at irregular visit times. The event (reaching deep
#' molecular response, MR4.5) occurs when the latent trajectory first crosses a
#' threshold; because the biomarker is only measured at visits, the event time
#' is interval-censored between the last visit below threshold (\eqn{L_i}) and
#' the first visit at or beyond it (\eqn{R_i}). Patients whose trajectory never
#' crosses within follow-up are right-censored at \eqn{C_i}.
#'
#' @param n Number of patients.
#' @param grid_by Nominal spacing between scheduled visits (months).
#' @param max_followup Maximum administrative follow-up time (months); each
#'   patient's censoring time is drawn between `min_followup` and this value.
#' @param min_followup Minimum administrative follow-up time (months).
#' @param visit_jitter SD of multiplicative timing noise on visit times.
#' @param threshold Latent log-biomarker threshold defining the event
#'   (e.g. `-4.5` for MR4.5 on a \eqn{\log_{10}} ratio scale).
#' @param b0_mean,b0_sd Mean and SD of the patient baseline \eqn{b_{0i}}.
#' @param slope_mean,slope_sd Mean and SD of the patient slope \eqn{b_{1i}}
#'   (negative slopes correspond to responders).
#' @param sigma Measurement-error SD of the observed biomarker.
#' @param seed Optional integer seed.
#'
#' @return A list with:
#'   \describe{
#'     \item{`long`}{long-format biomarker data: `patient_id`, `t_months`,
#'       `log_mrd`, and the noise-free `latent` value.}
#'     \item{`event`}{per-patient interval-censoring data: `patient_id`, `L`,
#'       `R`, `C`, `delta`, and the true crossing time `true_T`.}
#'     \item{`params`}{per-patient true `b0`, `b1`, and the generative settings.}
#'   }
#' @seealso [prepare_uddbart_data()], [uddbart()]
#' @export
#' @examples
#' sim <- simulate_uddbart_data(n = 50, seed = 1)
#' str(sim$event)
simulate_uddbart_data <- function(n = 200,
                                  grid_by = 3,
                                  max_followup = 60,
                                  min_followup = 24,
                                  visit_jitter = 0.25,
                                  threshold = -4.5,
                                  b0_mean = 0.7, b0_sd = 0.6,
                                  slope_mean = -0.10, slope_sd = 0.06,
                                  sigma = 0.3,
                                  seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  if (n < 1) .stop("`n` must be >= 1.")

  long_list <- vector("list", n)
  ev <- data.frame(
    patient_id = sprintf("U%04d", seq_len(n)),
    L = NA_real_, R = NA_real_, C = NA_real_,
    delta = 0L, true_T = NA_real_, stringsAsFactors = FALSE
  )
  b0v <- stats::rnorm(n, b0_mean, b0_sd)
  b1v <- stats::rnorm(n, slope_mean, slope_sd)

  for (i in seq_len(n)) {
    b0 <- b0v[i]; b1 <- b1v[i]
    C <- stats::runif(1, min_followup, max_followup)

    ## Scheduled visits with multiplicative jitter, plus a visit at C.
    base_t <- seq(grid_by, C, by = grid_by)
    if (!length(base_t)) base_t <- C
    jit <- base_t * (1 + stats::rnorm(length(base_t), 0, visit_jitter))
    vt <- sort(unique(pmin(C, pmax(0.1, jit))))
    vt <- unique(c(vt, C))

    ## True threshold crossing time.
    Tstar <- if (b1 < 0) (threshold - b0) / b1 else Inf

    if (is.finite(Tstar) && Tstar <= C) {
      delta <- 1L
      R <- min(vt[vt >= Tstar])
      Lcand <- vt[vt < Tstar]
      L <- if (length(Lcand)) max(Lcand) else 0
      obs_time <- R
    } else {
      delta <- 0L
      R <- C; L <- C; obs_time <- C
    }

    keep_t <- vt[vt <= obs_time + 1e-9]
    if (!length(keep_t)) keep_t <- vt[1]
    latent <- b0 + b1 * keep_t
    x <- latent + stats::rnorm(length(keep_t), 0, sigma)

    long_list[[i]] <- data.frame(
      patient_id = ev$patient_id[i],
      t_months = keep_t,
      log_mrd = x,
      latent = latent,
      stringsAsFactors = FALSE
    )
    ev$L[i] <- L; ev$R[i] <- R; ev$C[i] <- C
    ev$delta[i] <- delta
    ev$true_T[i] <- if (is.finite(Tstar)) Tstar else NA_real_
  }

  long <- do.call(rbind, long_list)
  rownames(long) <- NULL
  list(
    long = long,
    event = ev,
    params = data.frame(patient_id = ev$patient_id, b0 = b0v, b1 = b1v,
                        stringsAsFactors = FALSE)
  )
}
