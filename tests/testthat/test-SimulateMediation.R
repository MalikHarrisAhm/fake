test_that("the total effect is the direct plus the indirect effect, for every person", {
  set.seed(1)
  simul <- SimulateMediation(n = 500, pk = 5, pm = 3, direct = 0.7)
  expect_equal(unname(simul$truth["direct"]), 0.7)
  expect_equal(unname(simul$truth["indirect"]), unname(sum(simul$indirect_by)))
  expect_equal(unname(simul$truth["total"]), unname(simul$truth["direct"] + simul$truth["indirect"]))
  expect_equal(simul$y11 - simul$y00, rep(0.7 + sum(simul$indirect_by), 500))
  expect_equal(dim(simul$mdata), c(500, 3))
  expect_setequal(unique(simul$exposure), c(0, 1))
})

test_that("only the true mediators carry the indirect effect", {
  set.seed(2)
  simul <- SimulateMediation(n = 200, pk = 5, pm = 50, nu_m = 0.1)
  expect_true(all(simul$indirect_by[simul$theta_m[, 1] == 0] == 0))
  expect_true(all(simul$indirect_by[simul$theta_m[, 1] == 1] != 0))
})

test_that("the share exposed, a dose and levels", {
  set.seed(3)
  simul <- SimulateMediation(n = 1000, pk = 5, treat_p = 0.3, nu_conf = 1)
  expect_equal(mean(simul$propensity), 0.3, tolerance = 1e-6)
  set.seed(4)
  simul <- SimulateMediation(n = 300, pk = 5, exposure_type = "continuous")
  expect_true(length(unique(simul$exposure)) > 100)
  expect_null(simul$propensity)
  set.seed(5)
  simul <- SimulateMediation(n = 400, pk = 5, exposure_type = "levels", n_levels = 4)
  expect_setequal(unique(simul$exposure), 0:3)
})

test_that("the product of coefficients recovers the effects in a large sample", {
  set.seed(6)
  simul <- SimulateMediation(n = 5000, pk = 5, pm = 1, direct = 0.5, ev_xy = 0.7)
  a_hat <- coef(lm(simul$mdata[, 1] ~ simul$exposure + simul$xdata))[2]
  fit <- lm(simul$ydata ~ simul$exposure + simul$mdata + simul$xdata)
  expect_lt(abs(unname(a_hat * coef(fit)[3]) - unname(simul$truth["indirect"])), 0.1)
  expect_lt(abs(unname(coef(fit)[2]) - 0.5), 0.1)
})

test_that("inputs are checked", {
  expect_error(SimulateMediation(pm = 0))
  expect_error(SimulateMediation(treat_p = 1))
  expect_error(SimulateMediation(nu_m = 2))
  expect_error(SimulateMediation(exposure_type = "levels", n_levels = 1))
})
