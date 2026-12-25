test_that("weighted kernel densities replicate observations; chunks and grids change nothing", {
  set.seed(1)
  x <- rnorm(100)
  ct <- rep(1:4, 25)
  xgrid <- seq(-1.5, 1.5, 0.05)
  f <- kernelDensity(x, xgrid, weights = ct, bw = 0.5, no.dedup = TRUE)
  expect_equal(rep(as.numeric(f), 2), as.numeric(kernelDensity(rep(x, ct), rep(xgrid, 2), bw = 0.5)), tolerance = 1e-12)
  expect_equal(f, kernelDensity(x, xgrid, weights = ct, bw = 0.5, no.dedup = TRUE, chunks = 2), tolerance = 1e-12,
               ignore_attr = TRUE)
  grid <- kernelDensity(rep(x, ct), xgrid[c(1, 2, 1)], bw = 0.5, return.grid = TRUE)
  expect_equal(unname(grid), cbind(xgrid[c(1, 2, 1)], as.numeric(f[c(1, 2, 1)])), tolerance = 1e-12, ignore_attr = TRUE)
  expect_identical(colnames(grid)[2], "density")
  expect_error(kernelDensityCPP(x = matrix(rnorm(100), 10), xout = matrix(rnorm(100), 10),
                                weights = 1:10, bw = matrix(1:9)), "bw and xout must have")
})
