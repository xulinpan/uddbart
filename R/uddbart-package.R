#' uddbart: Unified Dynamic Deep BART for Interval-Censored Survival
#'
#' Implements the U-DDBART-IC framework: a unified latent-state Bayesian
#' nonparametric survival model for irregularly sampled longitudinal biomarker
#' data with interval-censored event times. The data flow is
#'
#' \deqn{\mathcal{H}_i(t) \rightarrow Z_i(t) \rightarrow \lambda_i(t)
#'       \rightarrow S_i(t) \rightarrow T_i,}
#'
#' where \eqn{\mathcal{H}_i(t)} is the biomarker history, \eqn{Z_i(t)} the
#' latent molecular-response state, \eqn{\lambda_i(t)} the discrete-time
#' interval hazard, and \eqn{S_i(t)} the survival function.
#'
#' @section Model:
#' On a fixed follow-up grid \eqn{0 = a_0 < a_1 < \cdots < a_K}, the hazard for
#' interval \eqn{(a_{k-1}, a_k]} is
#' \deqn{\mathrm{logit}(\lambda_{ik}) = f_{\mathcal{B}}(Z_{ik}, a_k),}
#' an optional logit-link BART sum-of-trees function, a glm fallback, or the
#' UDDBART-VI approximation. Survival follows from the discrete-time product
#' \eqn{S_i(a_k) = \prod_{\ell \le k} (1 - \lambda_{i\ell})}, and the
#' interval-censored likelihood contribution is
#' \deqn{\mathcal{L}_i = [S_i(L_i) - S_i(R_i)]^{\delta_i}\,[S_i(C_i)]^{1-\delta_i}.}
#'
#' @section Pipeline functions:
#' \describe{
#'   \item{\code{\link{simulate_uddbart_data}}}{simulate irregular biomarker
#'     trajectories and interval-censored event times.}
#'   \item{\code{\link{prepare_uddbart_data}}}{build the discrete-time grid and
#'     interval risk set with binary event indicators.}
#'   \item{\code{\link{construct_latent_state}}}{engineered latent-state
#'     features \eqn{Z_{ik}} from biomarker history.}
#'   \item{\code{\link{fit_bart_hazard}}}{fit the logit-link BART interval
#'     hazard.}
#'   \item{\code{\link{compute_survival_from_hazard}}}{discrete-time survival
#'     from interval hazards.}
#'   \item{\code{\link{interval_survival_likelihood}}}{interval-censored
#'     (log-)likelihood given a survival function.}
#'   \item{\code{\link{uddbart}}}{end-to-end model fit.}
#'   \item{\code{\link{predict.uddbart}}}{dynamic landmark risk
#'     \eqn{\pi_i(t,\tau) = 1 - S_i(t+\tau)/S_i(t)}.}
#' }
#'
#' @section Roadmap:
#' Version 0.1 uses engineered latent-state features. Version 0.2 will replace
#' them with a recurrent encoder
#' \eqn{Z_{ij} = \mathrm{GRU}_\theta(Z_{i,j-1}, X_{ij}, \Delta t_{ij})};
#' version 0.3 a fully Bayesian latent-state model \eqn{p(Z, \Theta \mid D)}.
#'
#' @keywords internal
"_PACKAGE"
