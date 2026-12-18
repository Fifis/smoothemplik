test_that("damped Newton reaches the minimiser and reports the gradient at the returned point", {
  f1 <- function(x) list(fn = x - log(x), gradient = 1 - 1/x, Hessian = matrix(1/x^2, 1, 1))
  expect_equal(dampedNewton(f1, 2)$par, 1, tolerance = 1e-10)
  f3 <- function(x) list(fn = sum(exp(x) + 0.5 * x^2), gradient = exp(x) + x, Hessian = diag(exp(x) + 1))
  expect_identical(dampedNewton(f3, seq(0.1, 5, length.out = 11))$convergence, 0L)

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
