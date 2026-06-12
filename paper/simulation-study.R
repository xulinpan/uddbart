## Simulation study for the U-DDBART-IC manuscript.
##
## Compares U-DDBART-IC against a landmark Cox model and a discrete-time
## logistic-GLM hazard (all sharing the same engineered latent state) under two
## data-generating mechanisms, with generative parameters calibrated to the
## bundled real CML cohort:
##   (A) threshold mechanism (the package simulator);
##   (B) a known discrete-time logistic hazard, for which the true dynamic risk
##       pi(t, tau) is available, enabling credible-interval coverage.
## Metrics: integrated IPCW Brier score, mean time-dependent AUC, and (DGP B)
## 95% credible-interval coverage.
##
## Run from the package root:  source("paper/simulation-study.R")
## Output: paper/results-simulation.csv, paper/results-coverage.csv

source("paper/R-common.R")

## ---- 0. calibrate generative parameters to the real cohort ----------------

data(cml_long); data(cml_event)
.first <- cml_long[order(cml_long$t_months), ]
.first <- .first[!duplicated(.first$patient_id), ]
REAL <- list(
  b0_mean   = mean(.first$log_mrd),
  b0_sd     = stats::sd(.first$log_mrd),
  sigma     = 0.45,                                   # measurement-error scale
  gap       = stats::median(diff(sort(cml_long$t_months[
                cml_long$patient_id == cml_long$patient_id[1]]))),
  max_fu    = as.numeric(stats::quantile(
                obs_time_of(cml_event), 0.95)),
  grid_by   = 3
)
message(sprintf("Calibrated from real data: b0=%.2f(%.2f), max_fu=%.0f",
                REAL$b0_mean, REAL$b0_sd, REAL$max_fu))

## ---- 1. known-hazard DGP (B) ----------------------------------------------
## True discrete-time hazard logit(lambda_k) = a0 + ax*Xtrue + as*slope + at*ak.
gen_hazard_dgp <- function(n, grid_by, max_fu, sigma,
                           b0_mean, b0_sd, slope_mean, slope_sd,
                           alpha, curved = FALSE, landmark, horizons) {
  ids <- sprintf("H%04d", seq_len(n))
  long <- vector("list", n)
  ev <- data.frame(patient_id = ids, L = NA_real_, R = NA_real_,
                   C = NA_real_, delta = 0L, stringsAsFactors = FALSE)
  Kmax <- ceiling((landmark + max(horizons)) / grid_by)
  grid <- seq(0, max(max_fu, landmark + max(horizons)), by = grid_by)
  a_lo <- grid[-length(grid)]; a_hi <- grid[-1L]
  truth <- vector("list", n)

  Xtrue <- function(b0, b1, cv, t) b0 + b1 * t + cv * (t / 12)^2

  for (i in seq_len(n)) {
    b0 <- stats::rnorm(1, b0_mean, b0_sd)
    b1 <- stats::rnorm(1, slope_mean, slope_sd)
    cv <- if (curved) stats::rnorm(1, 0.25, 0.1) else 0
    C  <- stats::runif(1, max_fu / 3, max_fu)
    ## irregular visits ~ quarterly with noise, up to C
    vt <- cumsum(stats::rgamma(40, shape = 4, scale = grid_by / 4))
    vt <- sort(unique(c(vt[vt <= C], C)))

    ## true hazards on the full grid using features frozen at each interval
    feat <- function(ref) {
      vis <- vt[vt <= ref + 1e-9]
      if (!length(vis)) vis <- vt[1]
      xs <- Xtrue(b0, b1, cv, vis)
      k <- length(xs)
      slope <- if (k >= 2) (xs[k] - xs[k - 1]) /
        max(vis[k] - vis[k - 1], 1e-6) else b1
      c(xcur = xs[k], slope = slope)
    }
    lam <- numeric(length(a_hi))
    for (k in seq_along(a_hi)) {
      f <- feat(a_lo[k])
      eta <- alpha[1] + alpha[2] * f["xcur"] + alpha[3] * f["slope"] +
        alpha[4] * a_hi[k]
      lam[k] <- stats::plogis(eta)
    }
    ## draw the event interval
    ev_k <- NA_integer_
    for (k in seq_along(a_hi)) {
      if (a_lo[k] >= C) break
      if (stats::rbinom(1, 1, lam[k]) == 1) { ev_k <- k; break }
    }
    if (!is.na(ev_k)) {
      ev$delta[i] <- 1L; ev$L[i] <- a_lo[ev_k]; ev$R[i] <- a_hi[ev_k]
      ev$C[i] <- C; obs <- a_hi[ev_k]
    } else {
      ev$delta[i] <- 0L; ev$L[i] <- C; ev$R[i] <- C; ev$C[i] <- C; obs <- C
    }
    keep <- vt[vt <= obs + 1e-9]; if (!length(keep)) keep <- vt[1]
    long[[i]] <- data.frame(
      patient_id = ids[i], t_months = keep,
      log_mrd = Xtrue(b0, b1, cv, keep) + stats::rnorm(length(keep), 0, sigma),
      stringsAsFactors = FALSE)

    ## true pi(t, tau): freeze features at landmark, use true hazards
    if (obs > landmark) {
      lam_lm <- numeric(length(a_hi))
      for (k in seq_along(a_hi)) {
        f <- feat(min(a_lo[k], landmark))
        eta <- alpha[1] + alpha[2] * f["xcur"] + alpha[3] * f["slope"] +
          alpha[4] * a_hi[k]
        lam_lm[k] <- stats::plogis(eta)
      }
      S <- cumprod(1 - lam_lm)
      St <- S[max(sum(a_hi <= landmark + 1e-9), 1)]
      truth[[i]] <- data.frame(
        patient_id = ids[i], landmark = landmark, horizon = horizons,
        pi_true = vapply(horizons, function(w) {
          Sk <- S[max(sum(a_hi <= landmark + w + 1e-9), 1)]
          1 - Sk / St
        }, numeric(1)))
    }
  }
  list(long = do.call(rbind, long), event = ev,
       truth = do.call(rbind, truth[!vapply(truth, is.null, logical(1))]))
}

## ---- 2. one replicate of one scenario -------------------------------------

LANDMARK <- 12
HORIZONS <- c(6, 12, 24)
BART_ARGS <- list(grid_by = 3, ntree = 50, ndpost = 400, nskip = 200)

one_rep <- function(rep_id, scenario) {
  n <- scenario$n; grid_by <- BART_ARGS$grid_by
  slope_sd <- if (scenario$signal == "strong") 0.08 else 0.03

  if (scenario$dgp == "threshold") {
    tr <- simulate_uddbart_data(n = n, grid_by = grid_by,
            max_followup = REAL$max_fu, b0_mean = REAL$b0_mean,
            b0_sd = REAL$b0_sd, slope_sd = slope_sd, sigma = REAL$sigma,
            seed = rep_id)
    te <- simulate_uddbart_data(n = n, grid_by = grid_by,
            max_followup = REAL$max_fu, b0_mean = REAL$b0_mean,
            b0_sd = REAL$b0_sd, slope_sd = slope_sd, sigma = REAL$sigma,
            seed = 9000 + rep_id)
    truth <- NULL
  } else {
    alpha <- c(-3.0, 0.45, 0.9, 0.01)               # known hazard coefficients
    set.seed(rep_id)
    tr <- gen_hazard_dgp(n, grid_by, REAL$max_fu, REAL$sigma, REAL$b0_mean,
            REAL$b0_sd, -0.10, slope_sd, alpha, scenario$curved,
            LANDMARK, HORIZONS)
    set.seed(9000 + rep_id)
    te <- gen_hazard_dgp(n, grid_by, REAL$max_fu, REAL$sigma, REAL$b0_mean,
            REAL$b0_sd, -0.10, slope_sd, alpha, scenario$curved,
            LANDMARK, HORIZONS)
    tr <- list(long = tr$long, event = tr$event)
    truth <- te$truth
  }

  fit <- do.call(uddbart, c(list(long = tr$long, event = tr$event,
                                 seed = rep_id), BART_ARGS))
  p_u <- pred_uddbart(fit, te$long, te$event, LANDMARK, HORIZONS)
  p_c <- pred_cox(tr$long, tr$event, te$long, te$event, LANDMARK, HORIZONS)
  p_g <- pred_glm(tr$long, tr$event, te$long, te$event, LANDMARK, HORIZONS,
                  grid_by)

  acc <- rbind(score_pred(p_u, te$event, "U-DDBART-IC"),
               score_pred(p_c, te$event, "Cox-landmark"),
               score_pred(p_g, te$event, "Discrete-GLM"))
  acc <- cbind(rep = rep_id, scenario[c("dgp", "n", "signal", "curved")], acc)

  cov <- NULL
  if (!is.null(truth) && !is.null(p_u)) {
    m <- merge(p_u, truth, by = c("patient_id", "landmark", "horizon"))
    if (nrow(m)) {
      cov <- do.call(rbind, lapply(HORIZONS, function(h) {
        s <- m[m$horizon == h, ]
        data.frame(rep = rep_id, dgp = scenario$dgp, n = scenario$n,
                   signal = scenario$signal, curved = scenario$curved,
                   horizon = h,
                   coverage = mean(s$pi_true >= s$risk_lower &
                                   s$pi_true <= s$risk_upper),
                   ci_width = mean(s$risk_upper - s$risk_lower),
                   bias = mean(s$risk - s$pi_true))
      }))
    }
  }
  list(acc = acc, cov = cov)
}

## ---- 3. scenario grid and run ---------------------------------------------

N_REP <- 20                       # increase for tighter Monte Carlo error
scenarios <- expand.grid(
  dgp = c("threshold", "hazard"),
  n = c(200L, 400L),
  signal = c("strong", "weak"),
  curved = FALSE, stringsAsFactors = FALSE)
## add a misspecified (curved-trajectory) hazard scenario
scenarios <- rbind(scenarios,
  data.frame(dgp = "hazard", n = 400L, signal = "strong", curved = TRUE))

acc_all <- list(); cov_all <- list()
for (s in seq_len(nrow(scenarios))) {
  sc <- scenarios[s, ]
  message(sprintf("[%d/%d] dgp=%s n=%d signal=%s curved=%s",
                  s, nrow(scenarios), sc$dgp, sc$n, sc$signal, sc$curved))
  for (r in seq_len(N_REP)) {
    res <- tryCatch(one_rep(r, sc), error = function(e) {
      message("  rep ", r, " failed: ", conditionMessage(e)); NULL })
    if (!is.null(res)) { acc_all[[length(acc_all) + 1]] <- res$acc
                         cov_all[[length(cov_all) + 1]] <- res$cov }
  }
}
acc <- do.call(rbind, acc_all)
cov <- do.call(rbind, cov_all[!vapply(cov_all, is.null, logical(1))])

## ---- 4. summarise ---------------------------------------------------------

agg <- function(x) c(m = mean(x, na.rm = TRUE),
                     se = stats::sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x))))
acc_sum <- do.call(rbind, by(acc, acc[c("dgp","n","signal","curved","model")],
  function(d) data.frame(d[1, c("dgp","n","signal","curved","model")],
    ibs = agg(d$ibs)["m"], ibs_se = agg(d$ibs)["se"],
    auc = agg(d$auc)["m"], auc_se = agg(d$auc)["se"])))
rownames(acc_sum) <- NULL
utils::write.csv(acc_sum, "paper/results-simulation.csv", row.names = FALSE)
message("Wrote paper/results-simulation.csv")
print(acc_sum, digits = 3)

if (!is.null(cov) && nrow(cov)) {
  cov_sum <- do.call(rbind, by(cov, cov[c("n","signal","curved","horizon")],
    function(d) data.frame(d[1, c("n","signal","curved","horizon")],
      coverage = mean(d$coverage), ci_width = mean(d$ci_width),
      bias = mean(d$bias))))
  rownames(cov_sum) <- NULL
  utils::write.csv(cov_sum, "paper/results-coverage.csv", row.names = FALSE)
  message("Wrote paper/results-coverage.csv")
  print(cov_sum, digits = 3)
}
