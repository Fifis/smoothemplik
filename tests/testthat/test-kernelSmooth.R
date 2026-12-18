test_that("local polynomials of degree p reproduce polynomials of degree p, also at the boundary", {
  x <- c(-3, -2.2, -1, -0.4, 0.3, 1.1, 2, 2.6, 3.4, 4)
  g <- c(-3, 0, 4)
  w <- 1:10
  for (p in 0:2) for (q in 0:p) {
    fit <- kernelSmooth(x, x^q, g, weights = w, bw = 2.5, degree = p, kernel = "epanechnikov", chunks = 2)
    expect_equal(as.numeric(fit), g^q, tolerance = 1e-12)
  }
  # A local quadratic needs three distinct points in every window.
  expect_warning(expect_warning(kernelSmooth(x, x, bw = 0.1, degree = 2), "numerically unstable"), "NA or Inf")
})


test_that("leave-one-out, robustness iterations, and de-duplication behave as intended", {
  set.seed(1)
  x <- c(-3, -2.2, -1, -0.4, 0.3, 1.1, 2, 2.6, 3.4, 4)
  y <- 1 + x + rnorm(10) / 10
  # With a flat kernel covering all the data, the LOO estimate is the mean of the others.
  expect_equal(as.numeric(kernelSmooth(x, y, bw = 100, kernel = "uniform", LOO = TRUE)), (sum(y) - y) / 9)
  # ... and the LOO local-linear estimate is the leave-one-out OLS prediction y - e / (1 - h).
  ols <- lm(y ~ x)
  expect_equal(as.numeric(kernelSmooth(x, y, bw = 100, kernel = "uniform", degree = 1, LOO = TRUE)),
               unname(y - residuals(ols) / (1 - hatvalues(ols))))
  expect_equal(kernelSmooth(x, y, bw = 1, LOO = TRUE, chunks = 1), kernelSmooth(x, y, bw = 1, LOO = TRUE, chunks = 3), ignore_attr = TRUE)
  expect_warning(kernelSmooth(x, y, 0, bw = 1, LOO = TRUE), "custom xout passed")

  # Huber and bisquare reweighting downweight a gross outlier.
  y[5] <- 30
  err <- function(...) abs(kernelSmooth(x, y, 0.3, bw = 3, degree = 1, kernel = "triangular", ...) - 1.3)
  expect_lt(err(robust.iterations = 3, robust = "huber"), err())
  expect_lt(err(robust.iterations = 3, robust = "bisquare"), err())

  xd <- rep(x, 1:10)
  yd <- rep(y, 1:10)
  a <- kernelSmooth(xd, yd, xd[c(1, 50, 3)], bw = 1.5, return.grid = TRUE)
  expect_equal(a, kernelSmooth(xd, yd, xd[c(1, 50, 3)], bw = 1.5, return.grid = TRUE, no.dedup = TRUE), ignore_attr = TRUE)
  expect_identical(a[, 1], xd[c(1, 50, 3)])
})


test_that("kernelSmooth rejects bad inputs and warns about undefined fits", {
  expect_error(kernelSmooth(c(1:9, NA), 1:10), "finite numeric values only")
  expect_error(kernelSmooth(1:10, 1:10, bw = 1, degree = 3), "degree must be 0, 1, or 2")
  expect_error(kernelSmooth(1:10, 1:10, bw = 1, robust = "foo"), "must be Huber")
  expect_warning(suppressMessages(kernelSmooth(c(1:9, NA), 1:10, bw = 2)), "Some smoothed values are NA or Inf")
  expect_warning(suppressMessages(kernelSmooth(c(1:9, NA), 1:10, bw = 2, kernel = "triangular")), "Some smoothed values are NaN")
  set.seed(1)
  expect_error(kernelSmoothCPP(x = matrix(rnorm(100), 10), y = 1:10, xout = matrix(rnorm(100), 10),
                               weights = 1:10, bw = matrix(1:9)), "bw and xout must have")
})
