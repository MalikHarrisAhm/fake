test_that("SimulateSurvival() returns the data and the truth", {
  sim <- withr::with_seed(1, SimulateSurvival(n = 100, pk = 10))
  expect_s3_class(sim, "simulation_survival")
  expect_true(all(c("xdata", "time", "status", "beta", "theta", "lp") %in% names(sim)))
  expect_equal(dim(sim$xdata), c(100L, 10L))
  expect_true(all(sim$time > 0))
  expect_true(all(sim$status %in% c(0, 1)))
  expect_identical(as.vector(sim$beta != 0), as.vector(sim$theta == 1))
  expect_equal(as.vector(sim$lp), as.vector(sim$xdata %*% sim$beta))
})

test_that("a Weibull with rho = 1 is the exponential", {
  e <- withr::with_seed(2, SimulateSurvival(n = 50, pk = 5, baseline = "exponential"))
  w <- withr::with_seed(2, SimulateSurvival(n = 50, pk = 5, baseline = "weibull", rho = 1))
  expect_equal(e$time, w$time)
})

test_that("the censored share hits its target, to within one person", {
  sim <- withr::with_seed(3, SimulateSurvival(n = 200, pk = 5, baseline = "weibull", rho = 1.5, censoring = 0.3))
  expect_lte(abs(mean(sim$status == 0) - 0.3), 1 / 200 + 1e-9)
})

test_that("follow_up censors everyone still event-free at the cut-off", {
  sim <- withr::with_seed(4, SimulateSurvival(n = 500, pk = 5, follow_up = 5))
  expect_true(all(sim$time <= 5))
  expect_true(all(sim$status[sim$event_time > 5] == 0))
})

test_that("bad censoring requests stop with a message naming the argument", {
  expect_error(SimulateSurvival(n = 50, pk = 5, censoring = 1.2), "censoring")
  expect_error(withr::with_seed(5, SimulateSurvival(n = 500, pk = 5, censoring = 0.05, follow_up = 0.1)), "follow_up")
})

test_that("interval censoring brackets the event time", {
  sim <- withr::with_seed(10, SimulateSurvival(n = 300, pk = 5, censoring = 0.2, visits = 1))
  found <- is.finite(sim$right)
  expect_true(all(sim$left[found] < sim$event_time[found] & sim$event_time[found] <= sim$right[found]))
  expect_true(all(sim$status[!found] == 0 | sim$event_time[!found] > sim$left[!found]))
})

test_that("incidence sets the expected share of events by the end of follow-up", {
  sim <- withr::with_seed(12, SimulateSurvival(n = 3000, pk = 5, incidence = 0.1, follow_up = 10))
  expect_lt(abs(mean(sim$status == 1) - 0.1), 0.02)
  expect_error(SimulateSurvival(n = 50, pk = 5, incidence = 0.1), "follow_up")
})

test_that("Gompertz times have the theoretical median", {
  sim <- withr::with_seed(13, SimulateSurvival(n = 5000, pk = 5, theta = rep(0, 5), baseline = "gompertz", lambda = 0.05, alpha = 0.2))
  expect_lt(abs(stats::median(sim$time) / (log(1 + 0.2 * log(2) / 0.05) / 0.2) - 1), 0.05)
})
