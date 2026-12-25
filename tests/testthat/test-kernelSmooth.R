test_that("local polynomials of degree p reproduce polynomials of degree p, also at the boundary", {
  x <- c(-3, -2.2, -1, -0.4, 0.3, 1.1, 2, 2.6, 3.4, 4)
  g <- c(-3, 0, 4)
  fit <- function(y, degree) {
    kernelSmooth(x, y, g, weights = 1:10, bw = 2.5, degree = degree, kernel = "epanechnikov", chunks = 2)
  }
  expect_equal(c(fit(0 * x + 3, 0), fit(3 + 2 * x, 1), fit(3 + 2 * x - x^2, 2)), c(3, 3, 3, 3 + 2 * g, 3 + 2 * g - g^2))
  # A local quadratic needs three points, and only the fourth window has so many.
  expect_warning(expect_warning(few <- kernelSmooth(x, x, bw = 0.75, degree = 2, kernel = "uniform"),
                                "numerically unstable"), "NA or Inf")
  expect_equal(which(!is.na(few)), 4)
})

test_that("leave-one-out fits predict every observation from the others", {
  x <- c(-3, -2.2, -1, -0.4, 0.3, 1.1, 2, 2.6, 3.4, 4)
  y <- c(1, 3, 2, 5, 4, 7, 5, 8, 9, 7)
  # A flat kernel that covers all the data yields means and least-squares lines.
  ols <- lm(y ~ x)
  flat <- function(...) as.numeric(kernelSmooth(x, y, bw = 100, kernel = "uniform", LOO = TRUE, ...))
  expect_equal(list(flat(), flat(chunks = 3), flat(degree = 1)),
               list((sum(y) - y) / 9, (sum(y) - y) / 9, unname(y - resid(ols) / (1 - hatvalues(ols)))))
  expect_warning(kernelSmooth(x, y, 0, bw = 1, LOO = TRUE), "custom xout passed")
})

test_that("robust iterations resist an outlier, and de-duplication does not change the fit", {
  x <- c(-3, -2.2, -1, -0.4, 0.3, 1.1, 2, 2.6, 3.4, 4)
  y <- 1 + x
  y[5] <- 30
  error <- function(...) abs(kernelSmooth(x, y, 0.3, bw = 3, degree = 1, kernel = "triangular", ...) - 1.3)
  expect_true(all(c(error(robust.iterations = 3, robust = "huber"),
                    error(robust.iterations = 3, robust = "bisquare")) < error()))
  i <- rep(1:10, 1:10)
  g <- x[c(7, 7, 2)]
  expect_equal(kernelSmooth(x[i], y[i], g, bw = 1.5, return.grid = TRUE),
               cbind(g, kernelSmooth(x[i], y[i], g, bw = 1.5, no.dedup = TRUE)), ignore_attr = TRUE)
  # The transformation to ranks leaves the returned grid on its own scale.
  line <- kernelSmooth(x[i], y[i], data.frame(g), bw = 0.7, degree = 1, PIT = TRUE, return.grid = TRUE)
  expect_equal(line, cbind(g, kernelSmooth(x, y, g, weights = 1:10, bw = 0.7, degree = 1, PIT = TRUE)),
               ignore_attr = TRUE)
})

test_that("kernelSmooth rejects bad inputs and warns about undefined fits", {
  expect_error(kernelSmooth(1:10, 1:10, bw = 1, degree = 3), "degree must be 0, 1, or 2")
  expect_error(kernelSmooth(1:10, 1:10, bw = 1, robust = "foo"), "must be Huber")
  expect_warning(suppressMessages(kernelSmooth(c(1:9, NA), 1:10, bw = 2)), "Some smoothed values are NA or Inf")
  expect_warning(suppressMessages(kernelSmooth(c(1:9, NA), 1:10, bw = 2, kernel = "triangular")),
                 "Some smoothed values are NaN")
})
