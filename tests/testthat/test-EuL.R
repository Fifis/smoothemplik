test_that("EuL validates the data, targets, and both kinds of weights", {
  a <- -4:4
  expect_error(EuL(c(a, NA)), "Non-finite observations")
  expect_error(EuL("a"), "numeric vector or matrix")
  expect_error(EuL(matrix(0, 0, 1)), "must not be empty")
  expect_error(EuL(a, mu = 1:2), "length of mu")
  expect_error(EuL(a, mu = NA), "Non-finite values of mu")
  expect_error(EuL(a, shift = 1), "Non-zero shift")
  expect_error(EuL(a, ct = 1:2), "length of ct")
  expect_error(EuL(z = a, ct = 1/a), "Non-finite weights")
  expect_error(EuL(z = a, vt = 1/a), "Non-finite weights")
  expect_error(EuL(a, ct = rep(-1, 9)), "total sum of observation weights")
  expect_warning(EuL(z = 1:10, mu = pi, vt = c(9:1, 1e-12), verbose = TRUE), "Positive counts closer to 0")
})


test_that("EuL returns the Hotelling-type statistic on the EL1 scale", {
  set.seed(1)
  z <- cbind(rnorm(20), rexp(20))
  ct <- rep(1:2, 10)
  mu <- c(0.3, 0.8)
  N <- sum(ct)
  zc <- drop(crossprod(ct, z)) / N
  Omega <- crossprod(sweep(z, 2, colMeans(z))) / nrow(z)  # Unit variance weights, normalised
  a <- EuL(z, mu = mu, ct = ct, return.weights = TRUE)
  b <- EuL(z, mu = mu, ct = ct, return.weights = TRUE, weight.control = list(renormalise = TRUE))
  expect_equal(-2 * a$logelr, N * drop(crossprod(zc - mu, solve(Omega, zc - mu))), tolerance = 1e-10)
  expect_equal(list(b$logelr, b$lam, b$wts), list(a$logelr / N, a$lam, a$wts), tolerance = 1e-10)
  # Integer counts equal replication if they also serve as variance weights, and the statistic agrees
  # with EL to first order near the mean
  expect_equal(EuL(z[rep(1:20, ct), ], mu = mu)$logelr, EuL(z, mu = mu, ct = ct, vt = ct)$logelr, tolerance = 1e-10)
  m <- colMeans(z) + c(0.02, -0.01)
  expect_equal(EuL(z, mu = m)$logelr, EL1(z, mu = m)$logelr, tolerance = 0.05)

  # Signed counts are admissible: the probabilities still satisfy both constraints exactly.
  f <- EuL(z = 1:6, ct = c(rep(1, 5), -0.9), mu = 3, return.weights = TRUE)
  expect_equal(c(sum(f$wts), sum(f$wts * 1:6), f$f.root), c(1, 3, 0), tolerance = 1e-12)
  expect_named(EuL(z = mtcars[, 1, drop = FALSE], mu = 20, return.weights = TRUE)$wts, rownames(mtcars))
})


test_that("exit codes of EuL", {
  expect_equal(EuL(-4:3)$exitcode, 0)
  expect_equal(EuL(1:5)$exitcode, 0)
  expect_equal(EuL(matrix(1:2, nrow = 1))$exitcode, 1)
  expect_equal(EuL(cbind(1:4, 2:5))$exitcode, 2)
})
