test_that("second-order kernels and their convolutions have the textbook closed forms", {
  x <- seq(-2.5, 2.5, 0.25)
  a <- abs(x)
  closed <- list(
    uniform      = list(0.5 * (a <= 1), (0.5 - 0.25 * a) * (a <= 2)),
    triangular   = list((1 - a) * (a <= 1), (a^3/2 - a^2 + 2/3) * (a <= 1) + (-a^3/6 + a^2 - 2*a + 4/3) * (a > 1 & a <= 2)),
    epanechnikov = list(0.75 * (1 - a^2) * (a <= 1), (-3/160 * a^5 + 3/8 * a^3 - 3/4 * a^2 + 3/5) * (a <= 2)),
    quartic      = list(15/16 * (1 - a^2)^2 * (a <= 1),
                        (-5/3584 * a^9 + 15/448 * a^7 - 15/32 * a^5 + 15/16 * a^4 - 15/14 * a^2 + 5/7) * (a <= 2)),
    gaussian     = list(dnorm(x), dnorm(x, sd = sqrt(2))))
  for (k in names(closed)) {
    expect_equal(as.numeric(kernelFunCPP(x, k, 2, FALSE)), closed[[k]][[1]], tolerance = 1e-15)
    expect_equal(as.numeric(kernelFunCPP(x, k, 2, TRUE)), closed[[k]][[2]], tolerance = 1e-13)
  }
  expect_error(kernelFun(1:5, kernel = "stuff"), "Invalid kernel type")
  X <- matrix(1:9, nrow = 3, dimnames = list(c("r1", "r2", "r3"), c("A", "B", "C")))
  expect_identical(dimnames(kernelFun(X)), dimnames(X))
  expect_equal(kernelFun(c(a = 0, b = 1), "epanechnikov"), c(a = 0.75, b = 0))
})


test_that("all kernels are symmetric densities whose first non-zero even moment is of the stated order", {
  g <- expand.grid(kernel = c("uniform", "triangular", "epanechnikov", "quartic", "gaussian"),
                   order = c(2, 4), convolution = c(FALSE, TRUE), stringsAsFactors = FALSE)
  m <- t(vapply(seq_len(nrow(g)), function(i) {
    f <- function(x) kernelFunCPP(x, g$kernel[i], g$order[i], g$convolution[i])
    lim <- if (g$kernel[i] == "gaussian") Inf else 1 + g$convolution[i]
    xs <- seq(0.05, min(lim, 3) + 0.45, length.out = 7)  # Also beyond the support
    c(vapply(c(0, 2, 4), function(p) integrate(function(x) x^p * f(x), -lim, lim, rel.tol = 1e-12)$value, 0),
      max(abs(f(xs) - f(-xs))))
  }, numeric(4)))
  expect_equal(m[, 1], rep(1, nrow(g)), tolerance = 1e-10)
  expect_equal(m[, 4], rep(0, nrow(g)))
  expect_true(all(m[g$order == 2, 2] > 0))
  expect_equal(m[g$order == 4, 2], rep(0, sum(g$order == 4)), tolerance = 1e-10)
  expect_true(all(m[g$order == 4, 3] < 0))  # Hence fourth-order kernels must take negative values
})
