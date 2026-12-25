test_that("the cross-validation criteria are the integrated squared error and the LOO mean squared error", {
  set.seed(1)
  x <- rnorm(15)
  y <- x^2 + rnorm(15)
  w <- runif(15, 1, 2)
  loo <- kernelSmooth(x, y, weights = w, bw = 0.8, LOO = TRUE)
  expect_equal(LSCV(x, y, bw = c(0.8, 0), weights = w), c(weighted.mean((y - loo)^2, w), Inf), ignore_attr = TRUE)
  # DCV(b) = int f^2 - 2 mean f_{-i}(X_i)
  f <- kernelDensity(x, bw = 0.8)
  ise <- integrate(function(t) kernelDensity(x, t, bw = 0.8, no.dedup = TRUE)^2, -Inf, Inf, rel.tol = 1e-10)$value
  expect_equal(DCV(x, bw = c(0.8, -1)), c(ise - 2 * mean((15 * f - dnorm(0) / 0.8) / 14), Inf), ignore_attr = TRUE,
               tolerance = 1e-10)

  # Matrix rows are candidate bandwidths; with same = TRUE a vector lists common bandwidths.
  X <- cbind(x, y)
  expect_equal(DCV(X, bw = rbind(c(0.5, 1), c(1, 1))), c(DCV(X, bw = c(0.5, 1)), DCV(X, bw = 1)), ignore_attr = TRUE)
  expect_equal(DCV(X, bw = c(0.5, 1), same = TRUE), c(DCV(X, bw = 0.5), DCV(X, bw = 1)), ignore_attr = TRUE)
  expect_equal(LSCV(X, y, bw = data.frame(c(0.5, 1), 1)), c(LSCV(X, y, bw = c(0.5, 1)), LSCV(X, y, bw = 1)),
               ignore_attr = TRUE)
  expect_equal(LSCV(X, y, bw = c(0.5, 1), same = TRUE), c(LSCV(X, y, bw = 0.5), LSCV(X, y, bw = 1)), ignore_attr = TRUE)

  # An observation without neighbours has no prediction.
  expect_equal(suppressWarnings(LSCV(1:3, 1:3, bw = 0.5, kernel = "uniform")), Inf, ignore_attr = TRUE)

  # Weights are counts: merging ties, or supplying their counts, leaves the criterion unchanged.
  xt <- rep(x, c(3, rep(1, 14)))
  expect_equal(c(DCV(xt, bw = 0.7), DCV(x, bw = 0.7, weights = c(3, rep(1, 14)))),
               rep(DCV(xt, bw = 0.7, no.dedup = TRUE), 2), ignore_attr = TRUE)
})
