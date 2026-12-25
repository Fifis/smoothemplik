test_that("Silverman's rule uses the canonical kernel constants and the normal reference in d dimensions", {
  x <- 1:32 / 4.69041575982343  # n = 32, n^(-1/5) = 1/2, sd(x) = 2
  expect_equal(bw.rot(x), 1.059223841048812, tolerance = 1e-15)
  # Ratios of canonical bandwidths (R(K) / mu_2(K)^2)^(1/5) to the Gaussian one (Marron and Nolan, 1988)
  ratios <- c(epanechnikov = 2.214, uniform = 1.740, triangular = 2.432, quartic = 2.623)
  expect_equal(vapply(names(ratios), function(k) bw.rot(x, kernel = k), 0) / bw.rot(x), ratios, tolerance = 1e-3)
  X <- cbind(x, rev(x)^2)
  expect_equal(bw.rot(X), apply(X, 2, sd) * (4 / (4 * 32))^(1/6), ignore_attr = TRUE)
  # With an outlier, the scale is the interquartile range relative to that of the standard normal distribution.
  x <- c(1:9, 100)
  expect_equal(bw.rot(x) / bw.rot(x, robust = FALSE), IQR(x) / (2 * qnorm(0.75)) / sd(x), tolerance = 1e-5)
})


test_that("Silverman's rule handles bad inputs", {
  expect_error(bw.rot(1:9, kernel = "custom"), "Wrong kernel type")
  expect_error(bw.rot(c(1:9, NA)), "There are missing values")
  expect_warning(bw.rot(c(1:9, NA), na.rm = TRUE), "input data contain missing values")
  expect_error(bw.rot(1:9, discontinuous = TRUE), "not implemented")
  expect_error(bw.rot(matrix(1, nrow = 1, ncol = 2)), "Could not compute")
  expect_identical(bw.rot(matrix(1, nrow = 2, ncol = 2)), c(1, 1))
})
