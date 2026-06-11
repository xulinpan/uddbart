#' Fit the logit-link BART interval hazard
#'
#' Fits the discrete-time interval hazard
#' \eqn{\mathrm{logit}(\lambda_{ik}) = f_{\mathcal{B}}(Z_{ik}, a_k)} with a
#' logit-link BART model (\code{\link[BART]{lbart}}), where each at-risk grid
#' interval contributes one binary observation `y`.
#'
#' @param Z Latent-state design matrix from [construct_latent_state()], one row
#'   per at-risk interval.
#' @param grid_time Numeric vector of interval end times \eqn{a_k} (the
#'   `t_end` column of the risk set), aligned to the rows of `Z`.
#' @param y Integer 0/1 event indicator, aligned to the rows of `Z`.
#' @param ntree,ndpost,nskip,keepevery BART hyper-parameters (number of trees,
#'   retained posterior draws, burn-in, and thinning).
#' @param sparse Logical; use the sparse Dirichlet variable-selection prior of
#'   `lbart`.
#' @param seed Optional integer seed.
#' @param verbose Logical; print BART progress.
#'
#' @return A list of class `"uddbart_hazard"` with the fitted `bart` model and
#'   the design-matrix column names `xnames`.
#' @seealso [uddbart()], [compute_survival_from_hazard()]
#' @export
#' @examples
#' \donttest{
#' sim <- simulate_uddbart_data(n = 60, seed = 1)
#' prep <- prepare_uddbart_data(sim$long, sim$event)
#' Z <- construct_latent_state(sim$long, prep$risk)
#' h <- fit_bart_hazard(Z, prep$risk$t_end, prep$risk$y,
#'                      ntree = 50, ndpost = 200, nskip = 100, seed = 1)
#' }
fit_bart_hazard <- function(Z, grid_time, y,
                            ntree = 200L, ndpost = 1000L,
                            nskip = 250L, keepevery = 1L,
                            sparse = FALSE, seed = NULL,
                            verbose = FALSE) {
  if (!requireNamespace("BART", quietly = TRUE)) {
    .stop("the 'BART' package is required but not installed.")
  }
  Z <- as.matrix(Z)
  if (nrow(Z) != length(grid_time) || nrow(Z) != length(y)) {
    .stop("`Z`, `grid_time` and `y` must have matching lengths.")
  }
  y <- as.integer(y)
  if (!all(y %in% c(0L, 1L))) .stop("`y` must be 0/1.")

  X <- cbind(Z, a_k = grid_time)
  if (!is.null(seed)) set.seed(seed)

  bart <- BART::lbart(
    x.train = X, y.train = y,
    ntree = ntree, ndpost = ndpost, nskip = nskip,
    keepevery = keepevery, sparse = sparse,
    printevery = if (verbose) max(1L, ndpost %/% 5L) else ndpost + nskip + 1L
  )
  structure(list(bart = bart, xnames = colnames(X)),
            class = "uddbart_hazard")
}

## In-sample posterior hazard draws from a fitted lbart: ndpost x n.
.lbart_prob_train <- function(bart) {
  if (!is.null(bart$prob.train)) return(bart$prob.train)
  ## lbart uses a logit link.
  stats::plogis(bart$yhat.train)
}

## Posterior hazard draws for new design rows: ndpost x n.
.lbart_prob_predict <- function(bart, newdata) {
  pr <- stats::predict(bart, newdata)
  if (is.list(pr)) {
    if (!is.null(pr$prob.test)) return(pr$prob.test)
    if (!is.null(pr$yhat.test)) return(stats::plogis(pr$yhat.test))
  }
  stats::plogis(pr)
}
