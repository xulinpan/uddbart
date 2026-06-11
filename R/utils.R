## Internal helpers (not exported).

.stop <- function(...) stop("uddbart: ", ..., call. = FALSE)

.require_cols <- function(df, cols, what = "data") {
  miss <- setdiff(cols, names(df))
  if (length(miss)) {
    .stop("`", what, "` is missing required column(s): ",
          paste(miss, collapse = ", "), ".")
  }
  invisible(TRUE)
}

## Posterior summary (mean and equal-tailed credible interval).
.post_summary <- function(draws, level = 0.95) {
  a <- (1 - level) / 2
  q <- stats::quantile(draws, probs = c(a, 1 - a), names = FALSE,
                       na.rm = TRUE)
  c(mean = mean(draws, na.rm = TRUE), lower = q[1], upper = q[2])
}

## Evaluate a discrete-time survival step function S defined on grid points
## `grid` (S[k] = S(grid[k]); grid[1] should be 0 with S = 1) at arbitrary
## times `at`, using last-value-carried-forward (S is right-continuous and
## constant on each interval (a_{k-1}, a_k]). Values at or before grid[1] are 1;
## beyond the last grid point, the last value is held.
.step_survival_at <- function(grid, S, at) {
  if (length(grid) != length(S)) .stop("grid and S length mismatch.")
  stats::approx(grid, S, xout = at, method = "constant", f = 0, rule = 2)$y
}
