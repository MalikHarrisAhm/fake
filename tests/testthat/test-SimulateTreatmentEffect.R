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

test_that("a dose: the outcome rises by tau per unit, and the truth is per unit", {
  set.seed(1)
  simul <- SimulateTreatmentEffect(n = 500, pk = 5, treat_type = "continuous", treat_beta = 2, nu_conf = 1)
  expect_equal(simul$y1 - simul$y0, simul$tau)
  expect_equal(as.numeric(simul$ydata), simul$y0 + simul$tau * simul$t)
  expect_equal(unname(simul$truth["ate"]), mean(simul$tau))
  expect_true(is.na(simul$truth["att"]) && is.na(simul$truth["atc"]))
  expect_true(length(unique(simul$t)) > 100)
})

test_that("levels: groups of about equal size, and the instrument only moves people up", {
  set.seed(2)
  simul <- SimulateTreatmentEffect(n = 600, pk = 5, treat_type = "levels", n_levels = 3)
  expect_setequal(unique(simul$t), 0:2)
  expect_true(all(abs(as.numeric(table(simul$t)) / 600 - 1 / 3) < 0.05))
  set.seed(3)
  simul <- SimulateTreatmentEffect(n = 300, pk = 5, treat_type = "levels", z_strength = 1)
  expect_true(all(simul$t1 >= simul$t0))
  expect_equal(unname(simul$truth["late"]), mean(simul$tau[simul$t1 > simul$t0]))
})

test_that("a dose or levels need a number outcome, and no overlap target", {
  expect_error(SimulateTreatmentEffect(treat_type = "continuous", family = "binomial", ev_xy = 0.7))
  expect_error(SimulateTreatmentEffect(treat_type = "levels", nu_conf = 1, ev_t = 0.7))
  expect_error(SimulateTreatmentEffect(treat_type = "levels", n_levels = 1))
})
