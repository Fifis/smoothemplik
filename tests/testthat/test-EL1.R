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


test_that("ordinary EL rejects exterior and proper-face targets on the eligible hull", {
  square <- as.matrix(expand.grid(x = c(-1, 1), y = c(-1, 1)))
  diamond <- rbind(c(1, 0), c(0, 1), c(-1, 0), c(0, -1))
  status <- function(z, mu, ...) EL1(z, mu = mu, ..., deriv = TRUE)[c("exitcode", "logelr", "deriv")]
  infeasible <- list(exitcode = 5L, logelr = -Inf, deriv = c(NA_real_, NA_real_))

  # Include a square vertex, a whole edge, and the original exterior target.
  for (target in list(c(0, 2), c(1, 1), c(1, 0))) expect_identical(status(square, target), infeasible)
  expect_identical(status(diamond, c(0.95, 0.95)), infeasible)  # Inside the coordinate box
  expect_identical(status(diamond, c(0.50, 0.50), newton.control = list(itermax = 1L)), infeasible)
  expect_identical(status(diamond, c(0.5 + 2^-49, 0.5)), infeasible)

  # For the simplex, the sum of the target coordinates certifies an oblique face
  # or exterior point even when each coordinate is strictly within its range.
  simplex <- rbind(0, diag(3))
  face <- c(3, 3, 2)/8
  expect_identical(status(simplex, face), infeasible)
  expect_identical(status(simplex, face + c(0, 0, 2^-49)), infeasible)

  # A zero-count row cannot turn a face of the eligible hull into an interior target.
  expect_identical(status(rbind(diamond, c(2, 2)), c(0.5, 0.5), ct = c(1, 1, 1, 1, 0)), infeasible)
  # A tiny positive count remains eligible if the caller disables truncation.
  expect_identical(status(diamond, c(0.5, 0.5), ct = c(1, 1, 1e-14, 1e-14), weight.control = list(tolerance = 0)),
                   infeasible)
  interior <- status(square, c(0.4, -0.3), newton.control = list(itermax = 1L))
  expect_identical(interior$exitcode, 1L)
  expect_identical(interior$logelr, -Inf)
  expect_true(all(is.na(interior$deriv)))
  unchecked <- status(square, c(0.4, -0.3), newton.control = list(itermax = 1L, gradtol = 10))
  expect_identical(unchecked, list(exitcode = 3L, logelr = -Inf, deriv = c(NA_real_, NA_real_)))
})


test_that("ordinary EL verifies probability mass and moments near a hull face", {
  # The sign pairs of the diamond give an exact fit on its north-east diagonal.
  diamond <- rbind(east = c(1, 0), north = c(0, 1), west = c(-1, 0), south = c(0, -1), dropped = c(3, 5))
  gap <- 2^-20
  target <- c(0.5 - gap, 0.5 - gap)
  ct <- c(1, 1, 1, 1, 0)
  expected <- setNames(c((1 - gap)/2, (1 - gap)/2, gap/2, gap/2, 0), rownames(diamond))
  for (units in list(c(1, 1), c(2^-30, 2^30))) {
    z <- sweep(diamond, 2L, units, "*")
    mu <- target * units
    fit <- EL1(z, mu = mu, ct = ct, return.weights = TRUE)
    expect_identical(fit$exitcode, 0L)
    expect_true(all(fit$wts[ct > 0] > 0))
    expect_equal(sum(fit$wts), 1, tolerance = 1e-9)
    expect_equal(fit$wts, expected, tolerance = 1e-9)
    residual <- crossprod(fit$wts, sweep(z, 2L, mu, "-")) / units
    expect_lt(max(abs(residual)), 1e-10)
    expect_equal(fit$logelr, sum(log(4 * expected[ct > 0])), tolerance = 1e-9)
    expect_equal(EL1(z, mu = mu, ct = ct)$logelr, fit$logelr)
  }
})


test_that("ordinary EL retains relative interiors and resolves near-dependent moments", {
  diamond <- rbind(c(1, 0), c(0, 1), c(-1, 0), c(0, -1))
  target <- c(1, 2)/8
  reference <- EL1(diamond, mu = target, return.weights = TRUE)
  map <- rbind(c(1, 1), c(0, 2^-24))
  fit <- EL1(diamond %*% map, mu = drop(target %*% map), return.weights = TRUE)
  expect_identical(fit$exitcode, 0L)
  expect_equal(fit[c("wts", "logelr")], reference[c("wts", "logelr")], tolerance = 1e-8)
  expect_lt(max(abs(drop(crossprod(fit$wts, diamond)) - target)), 1e-8)

  line <- cbind(-2:2, 4 * (-2:2))
  fit.line <- EL1(line, mu = c(0.5, 2), return.weights = TRUE)
  expect_identical(fit.line$exitcode, 0L)
  expect_equal(fit.line[c("wts", "logelr")], EL1(line[, 1L], mu = 0.5, return.weights = TRUE)[c("wts", "logelr")])
  expect_identical(EL1(line, mu = c(0.5, 2 + 2^-49))$exitcode, 5L)
  expect_equal(EL1(matrix(1, 4L, 2L), mu = c(1, 1), return.weights = TRUE)$wts, rep(0.25, 4L))
})
