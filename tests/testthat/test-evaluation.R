test_that("Brier score matches the hand-computed value (no censoring weight)", {
  pred <- data.frame(patient_id = c("a", "b", "c"), landmark = 0,
                     horizon = 12, risk = c(0.9, 0.2, 0.1))
  event <- data.frame(patient_id = c("a", "b", "c"),
                      R = c(6, 20, 30), C = c(6, 20, 30), delta = c(1, 1, 0))
  bs <- brier_score(pred, event)
  # a: event by 12 -> (0.1)^2 ; b: survives -> (0.8-1)^2 ; c: survives -> (0.9-1)^2
  expect_equal(bs$brier, mean(c(0.1^2, 0.2^2, 0.1^2)), tolerance = 1e-10)
  expect_equal(bs$n_events, 1L)
  expect_equal(attr(bs, "IBS"), bs$brier, tolerance = 1e-10)
})

test_that("perfect predictions give Brier 0 and AUC 1", {
  pred <- data.frame(patient_id = c("a", "b"), landmark = 0, horizon = 12,
                     risk = c(1, 0))
  event <- data.frame(patient_id = c("a", "b"), R = c(6, 100), C = c(6, 100),
                      delta = c(1, 1))
  expect_equal(brier_score(pred, event)$brier, 0, tolerance = 1e-10)

  pred2 <- data.frame(patient_id = c("a", "b", "c"), landmark = 0,
                      horizon = 12, risk = c(0.9, 0.2, 0.1))
  event2 <- data.frame(patient_id = c("a", "b", "c"),
                       R = c(6, 20, 30), C = c(6, 20, 30), delta = c(1, 1, 0))
  a <- auc_td(pred2, event2)
  expect_equal(a$auc, 1, tolerance = 1e-10)
  expect_equal(a$n_cases, 1L)
  expect_equal(a$n_controls, 2L)
})

test_that("AUC is 0.5 when cases and controls are indistinguishable", {
  pred <- data.frame(patient_id = c("a", "b"), landmark = 0, horizon = 12,
                     risk = c(0.5, 0.5))
  event <- data.frame(patient_id = c("a", "b"), R = c(6, 20), C = c(6, 20),
                      delta = c(1, 1))
  expect_equal(auc_td(pred, event)$auc, 0.5, tolerance = 1e-10)
})

test_that("calibration_table returns one row per bin with valid columns", {
  pred <- data.frame(patient_id = letters[1:6], landmark = 0, horizon = 12,
                     risk = c(0.9, 0.8, 0.5, 0.4, 0.2, 0.1))
  event <- data.frame(patient_id = letters[1:6],
                      R = c(6, 8, 20, 9, 30, 40), C = c(6, 8, 20, 9, 30, 40),
                      delta = c(1, 1, 0, 1, 0, 0))
  ct <- calibration_table(pred, event, horizon = 12, groups = 2)
  expect_equal(nrow(ct), 2L)
  expect_true(all(c("bin", "n", "pred_mean", "obs_rate") %in% names(ct)))
  expect_true(all(ct$pred_mean >= 0 & ct$pred_mean <= 1))
})

test_that("evaluation rejects multiple landmarks in pred", {
  pred <- data.frame(patient_id = c("a", "b"), landmark = c(0, 6),
                     horizon = 12, risk = c(0.5, 0.5))
  event <- data.frame(patient_id = c("a", "b"), R = c(6, 20), C = c(6, 20),
                      delta = c(1, 1))
  expect_error(brier_score(pred, event), "single landmark")
})
