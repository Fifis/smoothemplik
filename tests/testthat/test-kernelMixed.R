test_that("mixed smoothers factorise over the discrete cells", {
  set.seed(1)
  x <- rnorm(40)
  y <- x^2 + rnorm(40)
  by <- rep(1:2, 20)
  g <- c(-1, 0, 1)
  gb <- c(1, 2, 2)
  cell <- function(i) by == gb[i]
  # m(x, k) = E(Y | x, k) and f(x, k) = P(k) f(x | k)
  expect_equal(kernelMixedSmooth(x, y, by, xout = g, byout = gb, bw = 1),
               vapply(1:3, function(i) kernelSmooth(x[cell(i)], y[cell(i)], g[i], bw = 1), 0))
  expect_equal(kernelMixedDensity(x, by, xout = g, byout = gb, bw = 1),
               vapply(1:3, function(i) mean(cell(i)) * kernelDensity(x[cell(i)], g[i], bw = 1), 0))
  loo <- numeric(40)
  for (k in 1:2) loo[by == k] <- kernelSmooth(x[by == k], y[by == k], bw = 1, LOO = TRUE)
  expect_equal(kernelMixedSmooth(x, y, by, bw = 1, LOO = TRUE), loo)

  xr <- round(x)
  expect_equal(kernelMixedDensity(xr, by, bw = 2), kernelMixedDensity(xr, by, bw = 2, no.dedup = TRUE))
  expect_equal(kernelMixedSmooth(xr, y, by, xout = g, byout = gb, bw = 2),
               kernelMixedSmooth(xr, y, by, xout = g, byout = gb, bw = 2, no.dedup = TRUE))

  expect_error(kernelMixedSmooth(x, NULL, by, bw = 1), "mandatory 'y'")
  expect_error(kernelMixedDensity(x, by + 0.5, bw = 1), "must be an integer")
  expect_error(kernelMixedDensity(x, by[-1], bw = 1), "length of 'byout'")
  expect_error(kernelMixedDensity(x, by, xout = g, byout = 1:2, bw = 1), "length of 'byout'")
  expect_error(kernelMixedDensity(x, by, xout = g, byout = 1:3, bw = 1), "new values")
  expect_warning(kernelMixedDensity(x, c(3, by[-1]), bw = 1), "only 1 observation")
})
