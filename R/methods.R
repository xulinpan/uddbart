#' @rdname uddbart
#' @param x A `uddbart` object.
#' @param ... Further arguments (ignored).
#' @method print uddbart
#' @export
print.uddbart <- function(x, ...) {
  cat("U-DDBART-IC: Unified Dynamic Deep BART (interval-censored)\n")
  cat("Call:\n  ", deparse(x$call), "\n", sep = "")
  cat(sprintf("Patients         : %d\n", x$n_patients))
  cat(sprintf("At-risk intervals: %d (events: %d)\n",
              x$n_intervals, x$n_events))
  cat(sprintf("Grid             : %d points, [%g, %g]\n",
              length(x$grid), min(x$grid), max(x$grid)))
  cat(sprintf("Latent state     : 9 engineered features (v0.1)\n"))
  cat(sprintf("Hazard           : logit-link BART\n"))
  cat(sprintf("Interval loglik  : %.2f\n", x$loglik))
  invisible(x)
}

#' Summarise a U-DDBART-IC fit
#'
#' @param object A fitted [uddbart()] model.
#' @param ... Unused.
#' @return An object of class `"summary.uddbart"` with fit metadata and
#'   quantiles of the in-sample interval hazard.
#' @method summary uddbart
#' @export
summary.uddbart <- function(object, ...) {
  structure(
    list(
      call = object$call,
      n_patients = object$n_patients,
      n_intervals = object$n_intervals,
      n_events = object$n_events,
      grid = object$grid,
      loglik = object$loglik,
      hazard_summary = stats::quantile(object$surv$hazard,
                                       probs = c(0, .25, .5, .75, 1),
                                       names = TRUE)
    ),
    class = "summary.uddbart"
  )
}

#' @rdname summary.uddbart
#' @param x A `summary.uddbart` object.
#' @method print summary.uddbart
#' @export
print.summary.uddbart <- function(x, ...) {
  cat("U-DDBART-IC fit summary\n=======================\n")
  cat("Call:\n  ", deparse(x$call), "\n\n", sep = "")
  cat(sprintf("Patients         : %d\n", x$n_patients))
  cat(sprintf("At-risk intervals: %d (events: %d)\n",
              x$n_intervals, x$n_events))
  cat(sprintf("Grid points      : %d in [%g, %g]\n",
              length(x$grid), min(x$grid), max(x$grid)))
  cat(sprintf("Interval loglik  : %.2f\n", x$loglik))
  cat("\nIn-sample interval-hazard posterior mean (quantiles):\n")
  print(round(x$hazard_summary, 4))
  invisible(x)
}

#' Plot dynamic risk curves from a U-DDBART-IC fit
#'
#' Plots the dynamic risk \eqn{\pi_i(t,\tau)} (or survival ratio) as a function
#' of the horizon, one curve per (patient, landmark) prediction, with a shaded
#' posterior credible band.
#'
#' @param x A `uddbart` object (the fitted model).
#' @param pred A data frame from [predict.uddbart()] evaluated at several
#'   horizons. Required.
#' @param what `"risk"` (the default) or `"survival"`.
#' @param landmark Name of the landmark column used in `pred`.
#' @param add Logical; add to an existing plot.
#' @param ... Further graphical parameters passed to [graphics::lines()].
#' @return `pred`, invisibly.
#' @method plot uddbart
#' @export
plot.uddbart <- function(x, pred, what = c("risk", "survival"),
                         landmark = "landmark", add = FALSE, ...) {
  what <- match.arg(what)
  if (missing(pred)) {
    .stop("supply `pred` from predict() evaluated at several horizons.")
  }
  id <- x$cols$id
  pred$.grp <- interaction(pred[[id]], pred[[landmark]], drop = TRUE)
  groups <- split(pred, pred$.grp)
  ylab <- if (what == "risk") "Risk  pi(t, tau)" else "Conditional survival"
  yvar <- if (what == "risk") "risk" else "survival"

  if (!add) {
    xr <- range(pred[[landmark]] + pred$horizon)
    plot(NA, xlim = xr, ylim = c(0, 1), xlab = "Time (t + tau)", ylab = ylab,
         main = "U-DDBART-IC dynamic prediction")
    graphics::abline(v = unique(pred[[landmark]]), col = "grey85", lty = 2)
  }
  cols <- grDevices::hcl.colors(max(length(groups), 2), "Dark 3")
  for (g in seq_along(groups)) {
    gd <- groups[[g]]
    gd <- gd[order(gd$horizon), ]
    xt <- gd[[landmark]] + gd$horizon
    if (what == "risk") {
      graphics::polygon(c(xt, rev(xt)),
                        c(gd$risk_lower, rev(gd$risk_upper)),
                        col = grDevices::adjustcolor(cols[g], 0.2),
                        border = NA)
    }
    graphics::lines(xt, gd[[yvar]], col = cols[g], lwd = 2, ...)
  }
  invisible(pred)
}
