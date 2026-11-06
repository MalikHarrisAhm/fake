test_that("plot() works on SimulateRegression() output", {
  set.seed(1)
  simul <- SimulateRegression(n = 50, pk = 10)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  mygraph <- plot(simul)

  expect_s3_class(mygraph, "igraph")
  # the outcome is linked to each of its true predictors
  expect_equal(unname(igraph::degree(mygraph)["outcome1"]), sum(simul$theta[, 1]))
})
