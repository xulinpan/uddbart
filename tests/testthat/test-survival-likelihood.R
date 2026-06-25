test_that("survival is a per-patient cumulative product of (1 - hazard)", {
  sim <- simulate_uddbart_data(n = 15, seed = 3)
  prep <- prepare_uddbart_data(sim$long, sim$event, grid_by = 3)
  h <- 0.1
  S <- compute_survival_from_hazard(rep(h, nrow(prep$risk)), prep$risk)

  # within each patient, surv = (1-h)^interval_rank and is decreasing
  for (pid in unique(prep$risk$patient_id)) {
    sub <- S$summary[S$summary$patient_id == pid, ]
    sub <- sub[order(sub$interval), ]
    expect_equal(sub$surv, (1 - h)^seq_len(nrow(sub)), tolerance = 1e-10)
    expect_true(all(diff(sub$surv) <= 1e-12))
  }
  expect_true(all(S$summary$surv >= 0 & S$summary$surv <= 1))
})

test_that("latent-state features are finite and dimensioned correctly", {
  sim <- simulate_uddbart_data(n = 15, seed = 4)
  prep <- prepare_uddbart_data(sim$long, sim$event)
  Z <- construct_latent_state(sim$long, prep$risk)
  expect_equal(ncol(Z), 9L)
  expect_equal(nrow(Z), nrow(prep$risk))
  expect_true(all(is.finite(Z)))
  expect_true(all(Z[, "nvisit"] >= 0))
  # treattime equals interval start
  expect_equal(unname(Z[, "treattime"]), prep$risk$t_start)
})

test_that("interval likelihood matches the closed form on known survival", {
  # Two patients, explicit grid and survival, hand-computed likelihood.
  risk <- data.frame(
    patient_id = c("a", "a", "b", "b"),
    interval = c(1, 2, 1, 2),
    t_end = c(3, 6, 3, 6)
  )
  haz <- c(0.2, 0.3, 0.1, 0.1)               # per-row hazard
  S <- compute_survival_from_hazard(haz, risk)
  # a: S(3)=0.8, S(6)=0.56 ; b: S(3)=0.9, S(6)=0.81
  event <- data.frame(
    patient_id = c("a", "b"),
    L = c(3, 0), R = c(6, 0), C = c(6, 6),
    delta = c(1L, 0L)
  )
  ll <- interval_survival_likelihood(S$summary, event)
  # a (event in (3,6]): S(3)-S(6) = 0.8 - 0.56 = 0.24
  # b (censored at 6):  S(6) = 0.81
  expect_equal(ll$per_patient$lik, c(0.24, 0.81), tolerance = 1e-8)
  expect_equal(ll$loglik, sum(log(c(0.24, 0.81))), tolerance = 1e-8)
})
