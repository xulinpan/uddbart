test_that("simulator returns consistent interval-censored structure", {
  sim <- simulate_uddbart_data(n = 40, seed = 1)
  expect_true(all(c("patient_id", "t_months", "log_mrd") %in% names(sim$long)))
  expect_true(all(c("L", "R", "C", "delta") %in% names(sim$event)))
  ev <- sim$event
  expect_true(all(ev$delta %in% c(0L, 1L)))
  # events: L < R <= C; censored: visits exist
  e <- ev[ev$delta == 1, ]
  expect_true(all(e$L < e$R + 1e-9))
  expect_true(all(e$R <= e$C + 1e-9))
  # every patient has at least one visit
  expect_setequal(unique(sim$long$patient_id), ev$patient_id)
})

test_that("make_followup_grid builds a valid increasing grid from 0", {
  g <- make_followup_grid(by = 3, max_time = 24)
  expect_equal(g[1], 0)
  expect_true(all(diff(g) > 0))
  expect_equal(make_followup_grid(breaks = c(2, 5, 9))[1], 0)
})

test_that("prepare_uddbart_data encodes exactly one event interval per event", {
  sim <- simulate_uddbart_data(n = 50, seed = 2)
  prep <- prepare_uddbart_data(sim$long, sim$event, grid_by = 3)
  expect_true(all(c("patient_id", "interval", "t_start", "t_end", "y")
                  %in% names(prep$risk)))
  expect_true(all(prep$risk$t_end > prep$risk$t_start))
  # number of event intervals equals number of events
  n_event_pat <- sum(sim$event$delta)
  ev_per_pat <- tapply(prep$risk$y, prep$risk$patient_id, sum)
  expect_true(all(ev_per_pat <= 1L))
  expect_equal(sum(prep$risk$y), n_event_pat)
})
