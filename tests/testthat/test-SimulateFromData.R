make_real <- function() {
  withr::with_seed(1, data.frame(
    age = round(stats::rnorm(150, 60, 10)),
    bmi = stats::rlnorm(150, log(27), 0.15),
    smoker = stats::rbinom(150, 1, 0.3) == 1,
    stage = factor(sample(c("I", "II", "III"), 150, replace = TRUE, prob = c(0.5, 0.3, 0.2)), ordered = TRUE),
    group = sample(c("A", "B", "C"), 150, replace = TRUE)
  ))
}

test_that("SimulateFromData() keeps the columns, their types and the margins", {
  real <- make_real()
  real$bmi[1:15] <- NA
  sim <- withr::with_seed(2, SimulateFromData(real, n = 2000))
  expect_s3_class(sim, "simulation_from_data")
  expect_equal(names(sim$data), names(real))
  expect_equal(nrow(sim$data), 2000)
  expect_type(sim$data$smoker, "logical")
  expect_true(is.ordered(sim$data$stage))
  expect_equal(levels(sim$data$stage), levels(real$stage))
  expect_equal(unname(sim$types[c("bmi", "smoker", "stage", "group")]), c("continuous", "binary", "ordinal", "nominal"))
  expect_lt(abs(mean(sim$data$smoker) - mean(real$smoker)), 0.05)
  expect_lt(abs(mean(is.na(sim$data$bmi)) - 0.1), 0.03)
  expect_true(all(sim$data$age >= min(real$age) & sim$data$age <= max(real$age)))
})

test_that("the latent correlation matrix is a valid correlation matrix", {
  sim <- withr::with_seed(3, SimulateFromData(make_real()))
  expect_equal(unname(diag(sim$R)), rep(1, 5))
  expect_gt(min(eigen(sim$R)$values), 0)
})

test_that("no real row is copied", {
  real <- make_real()
  sim <- withr::with_seed(4, SimulateFromData(real))
  key <- function(d) apply(d, 1, paste, collapse = "|")
  expect_false(any(key(sim$data) %in% key(real)))
})

test_that("bad inputs stop with a message naming the argument", {
  expect_error(SimulateFromData(data.frame(x = 1:2)), "data")
  expect_error(SimulateFromData(make_real(), n = -1), "n")
})
