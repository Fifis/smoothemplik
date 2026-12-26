test_that("ET has the analytical fit of two observations from any start", {
  z <- c(-1, 1, -1e4)  # The probability of the remote observation underflows to zero
  ct <- c(3, 1, 1)
  mu <- 0.25
  p <- c(1 - mu, 1 + mu) / 2
  lam <- log(3 * p[2] / p[1]) / 2
  expected <- list(exitcode = 0L, lam = lam, wts = c(p, 0), logelr = -5 * sum(p * log(5 * p / ct[1:2])),
                   deriv = -5 * c(lam, 1 / (1 - mu^2)))
  # Starts that overflow, or that are worse than zero, are discarded.
  fits <- lapply(c(0, lam, -1000, .Machine$double.xmax), function(start) {
    ET(z, mu, ct, lambda.init = start, return.weights = TRUE, deriv = TRUE)[names(expected)]
  })
  expect_equal(fits, rep(list(expected), 4))

  # The share of the second count underflows, and the start overflows its tilt.
  lam <- (400 * log(10) - log(7)) / 2
  fit <- ET(z[1:2], mu = -0.75, ct = c(1e200, 1e-200), lambda.init = lam, weight.control = list(tolerance = 0))
  expect_equal(fit$logelr / 1e200, -0.875 * log(0.875) - 0.125 * (log(0.125) + 400 * log(10)))
})

test_that("ET is invariant to replication and affine maps", {
  # The counts are products of (3, 1) and (2, 1), so the two coordinates are tilted independently.
  z <- rbind(a = c(-1, -1), b = c(1, -1), c = c(-1, 1), d = c(1, 1), e = c(9, 9), f = c(-9, 9))
  ct <- c(6, 2, 3, 1, 0, 1e-12)
  capture.output(expect_warning(fit <- ET(as.data.frame(z), ct = ct, return.weights = TRUE, deriv = TRUE,
                                          newton.control = list(verbose = TRUE)), "closer to 0"))
  ray <- c(6, 4) / sqrt(52)  # From the weighted mean -(1/2, 1/3) to zero
  expect_equal(fit[c("lam", "wts", "logelr", "deriv")],
               list(lam = log(3:2) / 2, wts = c(a = 0.25, b = 0.25, c = 0.25, d = 0.25, e = 0, f = 0),
                    logelr = -3 * sum(log(3 / ct[1:4])), deriv = -12 * c(sum(ray * log(3:2) / 2), 1)))
  # Rounding errors add up over long runs of equal observations, and bounded fits have their own solver.
  A <- matrix(c(2, 1, 0, 3), 2)
  copies <- 5 + z[rep(1:4, 1000 * ct[1:4]), ] %*% A
  moved <- sapply(c(Inf, 9), function(upper) {
    copy <- ET(copies, mu = c(5, 5), upper = upper, weight.control = list(renormalise = TRUE))
    c(12 * copy$logelr, A %*% copy$lam)
  })
  expect_equal(moved, matrix(c(fit$logelr, fit$lam), 3, 2))
})

test_that("ET reports unfinished, unverified, and infeasible fits", {
  z <- c(-1, 1, 2)
  fits <- list(ET(z, 0.1, newton.control = list(itermax = 1), deriv = TRUE),
               ET(z, 0.1, newton.control = list(ftol = 1), deriv = TRUE), ET(z, 3, deriv = TRUE, return.weights = TRUE))
  expect_equal(lapply(fits, "[", c("exitcode", "logelr", "deriv")),
               lapply(c(1L, 3L, 5L), function(code) list(exitcode = code, logelr = -Inf, deriv = c(NA_real_, NA))))
  # A redundant moment leaves the probabilities identified, but not the curvature.
  capture.output(expect_warning(fit <- ET(cbind(z, 0), c(0.1, 0), deriv = TRUE, newton.control = list(verbose = TRUE)),
                                "second directional derivative"))
  expect_equal(fit[c("logelr", "deriv")],
               list(logelr = ET(z, 0.1)$logelr, deriv = c(ET(z, 0.1, deriv = TRUE)$deriv[1], NA)))
  expect_error(ET(z, ct = 1), "length of ct")
  expect_error(ET(z, lambda.init = 0:1), "length of lambda.init")
})
