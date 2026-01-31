test_that("cwgee_2stg runs and converges on simple data", {
  set.seed(123)
  n_clusters <- 10
  cluster_sizes <- rep(3, n_clusters)
  id <- rep(1:n_clusters, times = cluster_sizes)
  x <- rnorm(length(id))
  y <- rpois(length(id), lambda = exp(0.5 + 0.3 * x))
  data <- data.frame(id = id, x = x, y = y)
  
  # Test Independence
  fit_ind <- cwgee_2stg(y ~ x, data = data, id = "id", family = poisson(), corstr = "independence")
  expect_true(fit_ind$converged)
  expect_s3_class(fit_ind, "cwgee_2stg")
  
  # Test Exchangeable
  fit_exch <- cwgee_2stg(y ~ x, data = data, id = "id", family = poisson(), corstr = "exchangeable")
  expect_true(fit_exch$converged)
  
  # Test AR1
  fit_ar1 <- cwgee_2stg(y ~ x, data = data, id = "id", family = poisson(), corstr = "ar1")
  expect_true(fit_ar1$converged)
})

test_that("cwgee_2stg handles missing variables correctly", {
  data <- data.frame(a = 1:10, b = 1:10, id = rep(1:2, each = 5))
  expect_error(cwgee_2stg(y ~ x, data = data, id = "id"), "Variables not found in data")
})
