test_that("EL0 and EL1 agree with the analytical two-observation fit and its derivatives", {
  z <- c(-1, 1)
  ct <- c(3, 1)
  N <- sum(ct)
  mu <- 0.25
  p <- c(1 - mu, 1 + mu) / 2
  dp <- c(-0.5, 0.5)
  expected <- list(exitcode = 0L, wts = p, logelr = sum(ct * log(N * p / ct)),
                   deriv = c(sum(ct * dp / p), -sum(ct * dp^2 / p^2)))
  for (fit in list(EL0, EL1))
    expect_equal(fit(z, mu = mu, ct = ct, return.weights = TRUE, deriv = TRUE)[names(expected)], expected)

  # At the weighted mean the radial derivative vanishes in every dimension.
  X <- cbind(c(-1, 2, 0, 3, -2, 1), c(0, 1, -2, 1, 2, -1))
  expect_equal(EL1(X, mu = colMeans(X), deriv = TRUE)$deriv[1], 0, tolerance = 1e-12)

  # Unequal counts: the scalar solver works in the data coordinate, the vector solver along the ray.
  z <- c(1, 4, 5, 5, 6, 6)
  a <- EL0(z, mu = 1.2, ct = 1:6, deriv = TRUE, return.weights = TRUE)
  b <- EL1(z, mu = 1.2, ct = 1:6, deriv = TRUE, return.weights = TRUE)
  expect_equal(b[c("lam", "logelr", "wts")], a[c("lam", "logelr", "wts")], tolerance = 1e-10)
  expect_equal(b$deriv, a$deriv * c(-1, 1), tolerance = 1e-10)
})


test_that("a constant shift rescales the multiplier and the probabilities", {
  # 1 + s + lambda z = (1 + s)(1 + lambda0 z), so lambda = (1 + s) lambda0 and log-ELR falls by N log(1 + s).
  x <- c(-2, -1, 0.5, 1, 3)
  s <- 0.3
  for (fit in list(EL0, EL1)) {
    a <- fit(x, mu = 0.2, return.weights = TRUE)
    b <- fit(x, mu = 0.2, shift = s, return.weights = TRUE)
    expect_equal(c(b$lam / a$lam, b$logelr - a$logelr, sum(b$wts)), c(1 + s, -length(x) * log(1 + s), 1 / (1 + s)))
    expect_identical(b$exitcode, 0L)  # The FOC implies sum(wts * (1 + s)) = 1, not sum(wts) = 1
  }
  expect_error(EL1(x, shift = 1:2), "finite numeric scalar")
})


test_that("Owen's pseudo-logarithm gives the same finite statistic in both solvers outside the hull", {
  z <- c(-3, 1, 2, 4)
  control <- list(order = 2, lower = 0.25, upper = 2)
  fits <- lapply(c(-4, 0.5, 5), function(m) {
    a <- EL0(z, mu = m, log.control = control)
    b <- EL1(z, mu = m, log.control = control)
    c(a$logelr, a$lam, b$logelr, b$lam)
  })
  expect_true(all(is.finite(unlist(fits))))
  expect_equal(lapply(fits, `[`, 1:2), lapply(fits, `[`, 3:4), tolerance = 1e-10)
  # Inside the thresholds the pseudo-logarithm is the logarithm.
  expect_equal(fits[[2]][1], EL0(z, mu = 0.5)$logelr)
  # With the default lower threshold 1/n, every EL probability satisfies 1 + lambda z >= 1/n, so
  # the pseudo-likelihood equals EL everywhere inside the hull (Owen, 2001, Section 3.14).
  expect_equal(vapply(c(-2.5, 0.5, 3.5), function(m) EL0(z, mu = m, log.control = list(order = 2))$logelr, 0),
               vapply(c(-2.5, 0.5, 3.5), function(m) EL0(z, mu = m)$logelr, 0))
})


test_that("EL1 validates its inputs and does not report unconverged fits", {
  x <- c(-2, -1, 0.5, 1, 3)
  expect_error(EL1(x, mu = 1:2), "length of mu")
  expect_error(EL1(x, mu = NA), "Non-finite values of mu")
  expect_error(EL1(x, lambda.init = 1:2), "length of lambda.init")
  expect_error(EL1(x, lambda.init = Inf), "Non-finite starting lambdas")
  expect_error(EL1(x, log.control = list(order = 4, lower = 1:2)), "length of lower")
  expect_error(EL1(x, log.control = list(order = 4, upper = 1:2)), "length of upper")
  expect_equal(EL1(x, mu = 0.2, newton.control = list(itermax = 1))[c("logelr", "exitcode")], list(logelr = -Inf, exitcode = 1L))
  expect_warning(far <- EL1(x, mu = 5, deriv = TRUE, newton.control = list(verbose = TRUE)), "coordinate bounds")
  expect_equal(far[c("logelr", "deriv", "exitcode")], list(logelr = -Inf, deriv = c(NA_real_, NA_real_), exitcode = 5L))
})
