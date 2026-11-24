test_that("both potential outcomes are kept, and the treatment reveals one", {
  sim <- withr::with_seed(1, SimulateTreatmentEffect(n = 300, pk = 10, treat_beta = 1.5, nu_cate = 0.3))
  expect_s3_class(sim, "simulation_treatment")
  expect_equal(as.numeric(sim$ydata), ifelse(sim$t == 1, sim$y1, sim$y0))
  expect_equal(sim$y1 - sim$y0, sim$tau)
  expect_equal(sim$tau, as.vector(1.5 + sim$xdata %*% sim$delta))
  expect_equal(unname(sim$truth["att"]), mean(sim$tau[sim$t == 1]))
  expect_equal(unname(sim$truth["atc"]), mean(sim$tau[sim$t == 0]))
})

test_that("by default treatment is randomised", {
  sim <- withr::with_seed(2, SimulateTreatmentEffect(n = 200, pk = 10, treat_p = 0.3))
  expect_equal(sim$propensity, rep(0.3, 200))
  expect_length(sim$confounders, 0)
})

test_that("nu_conf and nu_treat build the treatment predictors, as in Fernando's script", {
  sim <- withr::with_seed(3, SimulateTreatmentEffect(n = 100, pk = 20, theta = c(rep(1, 6), rep(0, 14)), nu_conf = 0.5, nu_treat = 0.25))
  expect_equal(sum(sim$theta_t[1:6]), 3)
  expect_equal(sum(sim$theta_t[7:20]), 4)
  expect_length(sim$confounders, 3)
})

test_that("beta_sign and gamma_sign set the direction of confounding", {
  sim <- withr::with_seed(7, SimulateTreatmentEffect(n = 100, pk = 20, theta = c(rep(1, 6), rep(0, 14)), nu_conf = 1,
                                                     beta_sign = 1, gamma_sign = 1))
  expect_true(all(sim$beta[sim$theta == 1] > 0))
  expect_true(all(sim$gamma[sim$theta_t == 1] > 0))
})

test_that("ev_t sets the overlap and treat_p the share treated", {
  sim <- withr::with_seed(4, SimulateTreatmentEffect(n = 1000, pk = 10, nu_conf = 1, ev_t = 0.8, treat_p = 0.2))
  expect_equal(ExpectedConcordance(sim$propensity), 0.8, tolerance = 1e-6)
  expect_equal(mean(sim$propensity), 0.2, tolerance = 1e-6)
  expect_error(SimulateTreatmentEffect(n = 50, pk = 10, ev_t = 0.7), "ev_t")
  expect_error(SimulateTreatmentEffect(n = 50, pk = 10, nu_conf = 1, ev_t = 0.4), "ev_t")
})

test_that("the instrument has no defiers, and the LATE averages over the compliers", {
  sim <- withr::with_seed(5, SimulateTreatmentEffect(n = 500, pk = 10, u_strength = 1, z_strength = 2, nu_cate = 0.3))
  expect_true(all(sim$t1 >= sim$t0))
  expect_equal(sim$t, ifelse(sim$zdata == 1, sim$t1, sim$t0))
  expect_equal(unname(sim$truth["late"]), mean(sim$tau[sim$t1 > sim$t0]))
  expect_equal(ncol(sim$xdata), 10)
  expect_error(SimulateTreatmentEffect(n = 50, pk = 10, z_strength = -1), "z_strength")
})

test_that("a binary outcome keeps both worlds and reports risk differences", {
  sim <- withr::with_seed(6, SimulateTreatmentEffect(n = 1000, pk = 10, family = "binomial", ev_xy = 0.7, treat_beta = 1))
  expect_true(all(sim$y1 >= sim$y0))
  expect_equal(ExpectedConcordance(sim$p0), 0.7, tolerance = 1e-6)
  expect_equal(unname(sim$truth["ate"]), mean(sim$p1 - sim$p0))
})

test_that("bad inputs stop with a message naming the argument", {
  expect_error(SimulateTreatmentEffect(n = 50, pk = 10, treat_p = 1), "treat_p")
  expect_error(SimulateTreatmentEffect(n = 50, pk = 10, ev_xy = 0), "ev_xy")
  expect_error(SimulateTreatmentEffect(n = 50, pk = 10, nu_conf = 2), "nu_conf")
})
