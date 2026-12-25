test_that("damped Newton reaches the minimiser and reports the gradient at the returned point", {
  f1 <- function(x) list(fn = x - log(x), gradient = 1 - 1/x, Hessian = matrix(1/x^2, 1, 1))
  expect_equal(dampedNewton(f1, 2)$par, 1, tolerance = 1e-10)
  f3 <- function(x) list(fn = sum(exp(x) + 0.5 * x^2), gradient = exp(x) + x, Hessian = diag(exp(x) + 1))
  # At zero the quartic's Newton step is -1e8. Even the shortest backtrack
  # overshoots its minimum, while the gradient at the returned point is still 1e8.
  steep <- function(x) {
    t <- 1e8 * x
    list(fn = t^4 + t + x^2/2, gradient = 1e8 * (4*t^3 + 1) + x, Hessian = matrix(12e16*t^2 + 1))
  }
  stalled <- dampedNewton(steep, 0)
  expect_identical(list(dampedNewton(f3, seq(0.1, 5, length.out = 11))$convergence,
                        stalled$convergence, stalled$par, stalled$gradnorm), list(0L, 2L, 0, 1e8))

  # Two searches that end at the limits of double precision have converged. The first minimiser lies between
  # two doubles. In the second objective, the errors of the two compared values hide the last decrease, so
  # only the gradient can confirm the step to the minimum.
  between <- function(x) {
    gradient <- c(x[1] - 1e12 - 1/3, x[2])
    list(fn = sum(gradient^2) / 2, gradient = gradient, Hessian = diag(2))
  }
  noisy <- function(x) {
    error <- if (x == 1e-7) -1.5e-15 else 1.5e-15
    list(fn = 1 + x^2/2 + error, gradient = x, Hessian = matrix(1))
  }
  last <- dampedNewton(noisy, 1e-7)
  expect_error(dampedNewton(function(x) list(fn = x, gradient = x, Hessian = matrix(NaN)), 1),
               "code 4): Could not compute the Newton step", fixed = TRUE)
  expect_identical(c(dampedNewton(between, c(0, 1))$convergence, last$convergence), c(0L, 0L))
  expect_lt(last$gradnorm, 1e-12)

  # The ET dual for two points has an analytical multiplier; its objective is flat to
  # machine precision long before the gradient vanishes.
  fn <- function(lambda) {
    t <- tanh(lambda - log(3)/2)
    list(fn = log(cosh(lambda - log(3)/2)) - log(cosh(log(3)/2)) - lambda/4,
         gradient = t - 1/4, Hessian = matrix(1 - t^2, 1, 1))
  }
  a <- dampedNewton(fn, par = 0, thresh = 1e-30)
  expect_equal(a[c("convergence", "par", "gradnorm")],
               list(convergence = 0L, par = log(5)/2, gradnorm = abs(fn(a$par)$gradient)), tolerance = 1e-10)
  expect_lt(a$gradnorm, 1e-12)
})


test_that("rounding near the minimum does not invalidate a fit", {
  # Shifted and Taylor-logarithm EL rely on the exit code alone. Near the edge of the sample, a rule that
  # takes the rounding floor for a stall rejects about half of these fits.
  set.seed(1)
  codes <- replicate(25, {
    z <- rnorm(50)
    edge <- max(z) - 0.05 * diff(range(z))
    c(EL1(z, edge, shift = 0.05)$exitcode, EL1(z, edge, log.control = list(order = 4))$exitcode)
  })
  expect_true(all(codes == 0L))

  # The order of the observations changes only the rounding errors. A search that relies on the values alone
  # ends too early for about half of the orders of this sample, and the fit then fails its final check.
  set.seed(34)
  z <- rnorm(1000)
  expect_true(all(is.finite(replicate(30, as.numeric(ET(sample(z), 1)$logelr)))))
})


test_that("Newton controls are validated and distinguish solver tracing from wrapper diagnostics", {
  z <- c(-2, -1, 0.5, 1.5, 3)
  trace <- capture.output(invisible(ET(z, newton.control = list(verbose = TRUE))))
  quiet <- capture.output(invisible(GEL(z, type = "ET", verbose = TRUE, newton.control = list(verbose = FALSE))))
  expect_true(any(grepl("^Iter ", trace)) && !any(grepl("^Iter ", quiet)))
  expect_error(ET(z, newton.control = list(itermax = 10L, iters = 5L)), "Unknown newton.control entries")
  expect_error(ET(z, newton.control = list(1L)), "named list")
  expect_error(GEL(z, type = "EuL", newton.control = list(itermax = 10L)), "only verbose")
  expect_error(EL(z, type = "EL1", newton.control = list(itermax = 0L)), "Invalid iteration limit")
  expect_error(GEL(z, type = "CR", gamma = 0.6, newton.control = list(itermax = 0L)), "Invalid iteration limit")
})
