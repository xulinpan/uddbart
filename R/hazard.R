#' Fit the logit-link interval hazard
#'
#' Fits the discrete-time interval hazard
#' \eqn{\mathrm{logit}(\lambda_{ik}) = f(Z_{ik}, a_k)}. If the optional
#' `BART` package is installed, a logit-link BART model is used; otherwise the
#' function falls back to a binomial `glm`.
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
#' @return A list of class `"uddbart_hazard"` with the fitted model, backend
#'   method, training design, and design-matrix column names `xnames`.
#' @seealso [uddbart()], [compute_survival_from_hazard()]
#' @export
#' @examples
#' \donttest{
#' sim <- simulate_uddbart_data(n = 40, seed = 1)
#' prep <- prepare_uddbart_data(sim$long, sim$event)
#' Z <- construct_latent_state(sim$long, prep$risk)
#' h <- fit_bart_hazard(Z, prep$risk$t_end, prep$risk$y,
#'                      ntree = 20, ndpost = 50, nskip = 25, seed = 1)
#' }
fit_bart_hazard <- function(Z, grid_time, y,
                            ntree = 200L, ndpost = 1000L,
                            nskip = 250L, keepevery = 1L,
                            sparse = FALSE, seed = NULL,
                            verbose = FALSE) {
  Z <- as.matrix(Z)
  if (nrow(Z) != length(grid_time) || nrow(Z) != length(y)) {
    .stop("`Z`, `grid_time` and `y` must have matching lengths.")
  }
  y <- as.integer(y)
  if (!all(y %in% c(0L, 1L))) .stop("`y` must be 0/1.")

  X <- cbind(Z, a_k = grid_time)
  .use_local_seed(seed)

  if (requireNamespace("BART", quietly = TRUE)) {
    bart <- BART::lbart(
      x.train = X, y.train = y,
      ntree = ntree, ndpost = ndpost, nskip = nskip,
      keepevery = keepevery, sparse = sparse,
      printevery = if (verbose) max(1L, ndpost %/% 5L) else ndpost + nskip + 1L
    )
    return(structure(
      list(method = "BART", bart = bart, fitted_model = bart,
           xnames = colnames(X), x_train = X, y = y),
      class = "uddbart_hazard"
    ))
  }

  model_data <- data.frame(y = y, X, check.names = FALSE)
  glm_fit <- suppressWarnings(
    stats::glm(y ~ ., data = model_data, family = stats::binomial())
  )
  structure(
    list(method = "glm_fallback", fitted_model = glm_fit,
         xnames = colnames(X), x_train = X, y = y),
    class = "uddbart_hazard"
  )
}

#' Fit the UDDBART-VI interval hazard
#'
#' Fits a lightweight Gaussian variational approximation to the logistic
#' discrete-time hazard coefficients using the same latent-state design as
#' [fit_bart_hazard()]. This backend requires only base R and `stats`.
#'
#' @inheritParams fit_bart_hazard
#' @param prior_sd Prior standard deviation for non-intercept coefficients.
#' @param max_iter Maximum Newton/variational optimization iterations.
#' @param tol Convergence tolerance.
#' @param ndraw Number of coefficient draws from the variational approximation.
#'
#' @return A list of class `c("uddbart_vi", "uddbart_hazard")`.
#' @export
fit_uddbart_vi <- function(Z, grid_time, y, prior_sd = 2.5,
                           max_iter = 100L, tol = 1e-6,
                           ndraw = 1000L, seed = NULL, verbose = FALSE) {
  Z <- as.matrix(Z)
  if (nrow(Z) != length(grid_time) || nrow(Z) != length(y)) {
    .stop("`Z`, `grid_time` and `y` must have matching lengths.")
  }
  y <- as.integer(y)
  if (!all(y %in% c(0L, 1L))) .stop("`y` must be 0/1.")
  if (prior_sd <= 0) .stop("`prior_sd` must be positive.")

  X <- cbind(Z, a_k = grid_time)
  X <- .clean_design(X)
  X1 <- cbind("(Intercept)" = 1, X)
  prior_precision <- c(1 / 100^2, rep(1 / prior_sd^2, ncol(X1) - 1L))
  beta <- numeric(ncol(X1))
  names(beta) <- colnames(X1)
  objective <- numeric(max_iter)
  converged <- FALSE

  for (iter in seq_len(max_iter)) {
    eta <- drop(X1 %*% beta)
    p <- pmin(pmax(stats::plogis(eta), 1e-8), 1 - 1e-8)
    w <- p * (1 - p)
    gradient <- drop(crossprod(X1, y - p)) - prior_precision * beta
    precision <- crossprod(X1 * sqrt(w), X1) + diag(prior_precision, ncol(X1))
    step <- .solve_with_jitter(precision, gradient)
    beta <- beta + step
    objective[iter] <- sum(y * log(p) + (1 - y) * log1p(-p)) -
      0.5 * sum(prior_precision * beta^2)
    if (max(abs(step)) < tol) {
      converged <- TRUE
      objective <- objective[seq_len(iter)]
      break
    }
  }

  eta <- drop(X1 %*% beta)
  p <- pmin(pmax(stats::plogis(eta), 1e-8), 1 - 1e-8)
  w <- p * (1 - p)
  precision <- crossprod(X1 * sqrt(w), X1) + diag(prior_precision, ncol(X1))
  covariance <- .solve_with_jitter(precision, diag(ncol(X1)))
  beta_draws <- .draw_vi_coefficients(beta, covariance, ndraw, seed)
  haz_draws <- if (ndraw > 0L) {
    t(.plogis_matrix(X1 %*% t(beta_draws)))
  } else {
    matrix(p, nrow = 1L)
  }

  structure(
    list(
      method = "vi",
      fitted_model = list(coef = beta, covariance = covariance,
                          coef_draws = beta_draws, objective = objective,
                          converged = converged, iterations = length(objective)),
      xnames = colnames(X),
      x_train = X,
      y = y,
      hazard_draws = haz_draws,
      predicted_hazard_mean = colMeans(haz_draws)
    ),
    class = c("uddbart_vi", "uddbart_hazard")
  )
}

## In-sample posterior hazard draws from any fitted hazard backend: draws x n.
.hazard_prob_train <- function(hazard) {
  if (identical(hazard$method, "BART")) {
    bart <- hazard$bart
    if (!is.null(bart$prob.train)) return(bart$prob.train)
    return(stats::plogis(bart$yhat.train))
  }
  if (identical(hazard$method, "glm_fallback")) {
    p <- as.numeric(stats::predict(hazard$fitted_model, type = "response"))
    return(matrix(pmin(pmax(p, 1e-8), 1 - 1e-8), nrow = 1L))
  }
  if (identical(hazard$method, "vi")) {
    return(hazard$hazard_draws)
  }
  .stop("unknown hazard backend: ", hazard$method)
}

## Posterior hazard draws for new design rows: draws x n.
.hazard_prob_predict <- function(hazard, newdata) {
  newdata <- .clean_design(as.matrix(newdata))
  if (identical(hazard$method, "BART")) {
    pr <- stats::predict(hazard$bart, newdata)
    if (is.list(pr)) {
      if (!is.null(pr$prob.test)) return(pr$prob.test)
      if (!is.null(pr$yhat.test)) return(stats::plogis(pr$yhat.test))
    }
    return(stats::plogis(pr))
  }
  if (identical(hazard$method, "glm_fallback")) {
    nd <- as.data.frame(newdata, check.names = FALSE)
    p <- as.numeric(stats::predict(hazard$fitted_model, newdata = nd,
                                   type = "response"))
    return(matrix(pmin(pmax(p, 1e-8), 1 - 1e-8), nrow = 1L))
  }
  if (identical(hazard$method, "vi")) {
    X1 <- cbind("(Intercept)" = 1, newdata)
    return(t(.plogis_matrix(X1 %*% t(hazard$fitted_model$coef_draws))))
  }
  .stop("unknown hazard backend: ", hazard$method)
}

.clean_design <- function(X) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  for (j in seq_len(ncol(X))) {
    values <- X[, j]
    values[!is.finite(values)] <- NA_real_
    if (anyNA(values)) {
      fill <- if (all(is.na(values))) 0 else stats::median(values, na.rm = TRUE)
      values[is.na(values)] <- fill
    }
    X[, j] <- values
  }
  X
}

.solve_with_jitter <- function(a, b, jitter = 1e-8, max_tries = 6L) {
  for (i in seq_len(max_tries)) {
    out <- try(solve(a + diag(jitter, nrow(a)), b), silent = TRUE)
    if (!inherits(out, "try-error")) return(out)
    jitter <- jitter * 10
  }
  .stop("could not solve variational precision system.")
}

.draw_vi_coefficients <- function(mean, covariance, ndraw, seed = NULL) {
  if (ndraw <= 0L) {
    return(matrix(numeric(), nrow = 0L, ncol = length(mean),
                  dimnames = list(NULL, names(mean))))
  }
  .use_local_seed(seed)
  chol_cov <- .chol_with_jitter(covariance)
  z <- matrix(stats::rnorm(ndraw * length(mean)), nrow = ndraw)
  draws <- sweep(z %*% chol_cov, 2L, mean, "+")
  colnames(draws) <- names(mean)
  draws
}

.chol_with_jitter <- function(a, jitter = 1e-8, max_tries = 6L) {
  for (i in seq_len(max_tries)) {
    out <- try(chol(a + diag(jitter, nrow(a))), silent = TRUE)
    if (!inherits(out, "try-error")) return(out)
    jitter <- jitter * 10
  }
  .stop("could not factor variational covariance matrix.")
}

.plogis_matrix <- function(x) {
  matrix(stats::plogis(as.numeric(x)), nrow = nrow(x), ncol = ncol(x))
}
