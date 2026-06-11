test_that("uddbart fits and predicts bounded, monotone dynamic risk", {
  skip_on_cran()
  skip_if_not_installed("BART")
  sim <- simulate_uddbart_data(n = 120, seed = 1)
  fit <- uddbart(sim$long, sim$event, grid_by = 3,
                 ntree = 40, ndpost = 150, nskip = 80, seed = 1)

  expect_s3_class(fit, "uddbart")
  expect_true(is.finite(fit$loglik))
  expect_equal(fit$n_events, sum(sim$event$delta))
  expect_true(all(fit$surv$surv >= 0 & fit$surv$surv <= 1))

  nd <- data.frame(patient_id = sim$event$patient_id[1:4], landmark = 12)
  pr <- predict(fit, sim$long, nd, horizon = c(6, 12, 24, 36))

  expect_true(all(c("risk", "risk_lower", "risk_upper", "survival")
                  %in% names(pr)))
  expect_true(all(pr$risk >= 0 & pr$risk <= 1))
  expect_true(all(pr$risk_lower <= pr$risk + 1e-8))
  expect_true(all(pr$risk_upper >= pr$risk - 1e-8))
  expect_equal(pr$survival, 1 - pr$risk, tolerance = 1e-8)

  # pi(t, tau) is non-decreasing in tau for each patient
  for (pid in unique(pr$patient_id)) {
    r <- pr$risk[pr$patient_id == pid][order(pr$horizon[pr$patient_id == pid])]
    expect_true(all(diff(r) >= -1e-8))
  }
})

test_that("steeper responders get higher predicted risk", {
  skip_on_cran()
  skip_if_not_installed("BART")
  sim <- simulate_uddbart_data(n = 150, seed = 7)
  fit <- uddbart(sim$long, sim$event, grid_by = 3,
                 ntree = 50, ndpost = 200, nskip = 100, seed = 1)
  # rank patients by observed decline; compare top vs bottom decile risk
  last <- do.call(rbind, lapply(split(sim$long, sim$long$patient_id),
    function(g) g[which.max(g$t_months), ]))
  base <- do.call(rbind, lapply(split(sim$long, sim$long$patient_id),
    function(g) g[which.min(g$t_months), ]))
  decline <- base$log_mrd - last$log_mrd
  names(decline) <- base$patient_id
  hi <- names(sort(decline, decreasing = TRUE))[1:15]
  lo <- names(sort(decline))[1:15]
  nd <- data.frame(patient_id = c(hi, lo), landmark = 12)
  pr <- predict(fit, sim$long, nd, horizon = 24)
  risk <- setNames(pr$risk, pr$patient_id)
  expect_gt(mean(risk[hi]), mean(risk[lo]))
})
