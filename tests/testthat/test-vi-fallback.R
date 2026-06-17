test_that("glm fallback hazard works without BART", {
  sim <- simulate_uddbart_data(n = 30, seed = 11)
  prep <- prepare_uddbart_data(sim$long, sim$event)
  Z <- construct_latent_state(sim$long, prep$risk)

  haz <- fit_bart_hazard(Z, prep$risk$t_end, prep$risk$y, seed = 1)

  expect_s3_class(haz, "uddbart_hazard")
  expect_true(haz$method %in% c("BART", "glm_fallback"))
  H <- uddbart:::.hazard_prob_train(haz)
  expect_equal(ncol(H), nrow(prep$risk))
  expect_true(all(H >= 0 & H <= 1))
})

test_that("UDDBART-VI fits and predicts without BART", {
  sim <- simulate_uddbart_data(n = 30, seed = 12)
  fit <- uddbart(sim$long, sim$event, grid_by = 3,
                 engine = "vi", ndpost = 25, seed = 1)

  expect_s3_class(fit, "uddbart")
  expect_s3_class(fit$hazard, "uddbart_vi")
  expect_equal(fit$engine, "vi")
  expect_true(is.finite(fit$loglik))

  nd <- data.frame(patient_id = sim$event$patient_id[1:3], landmark = 12)
  pr <- predict(fit, sim$long, nd, horizon = c(6, 12))

  expect_true(all(c("risk", "risk_lower", "risk_upper", "survival") %in% names(pr)))
  expect_true(all(pr$risk >= 0 & pr$risk <= 1))
  expect_equal(pr$survival, 1 - pr$risk, tolerance = 1e-8)
})
