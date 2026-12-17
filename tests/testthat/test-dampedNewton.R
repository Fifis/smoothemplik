test_that("Damped Newton search works as expected", {
  f1 <- function(x) list(fn = x - log(x), gradient = 1 - 1/x, Hessian = matrix(1/x^2, 1, 1))
  o1 <- optim(2, function(x) f1(x)[["fn"]], gr = function(x) f1(x)[["gradient"]], method = "BFGS")
  o2 <- dampedNewton(f1, 2)
  expect_equal(o1$par, o2$par, tolerance = 1e-6)

  # The minimum of f3 should be roughly at -0.57
  f3 <- function(x) list(fn = sum(exp(x) + 0.5 * x^2), gradient = exp(x) + x, Hessian =  diag(exp(x) + 1))
  o3 <- dampedNewton(f3, seq(0.1, 5, length.out = 11))
  expect_identical(o3$convergence, 0L)
})

test_that("Newton steps improve the gradient below objective precision", {
  fn <- function(lambda) {
    t <- tanh(lambda - log(3)/2)
    list(fn = log(cosh(lambda - log(3)/2)) - log(cosh(log(3)/2)) - lambda/4,
      gradient = t - 1/4, Hessian = matrix(1 - t^2, 1, 1))
  }
  lam <- log(5)/2
  a <- dampedNewton(fn, par = 0, thresh = 1e-30)

  expect_identical(a$convergence, 0L)
  expect_equal(a$par, lam, tolerance = 1e-10)

  # Check the actual gradient independently of the reported diagnostic
  expect_lt(abs(fn(a$par)$gradient), 1e-12)

  # The returned gradient must refer to the returned parameter
  expect_equal(a$gradnorm, abs(fn(a$par)$gradient), tolerance = 1e-12)
})

test_that("Newton controls reach the selected solver through the wrappers", {
  z <- c(-2, -1, 0.5, 1.5, 3)
  invalid <- list(itermax = 0L)
  expect_error(EL(z, type = "EL1", newton.control = invalid), "Invalid iteration limit")
  expect_error(GEL(z, type = "CR", gamma = 0.6, newton.control = invalid), "Invalid iteration limit")
  expect_error(ExGEL1(z, mu = 0, gamma = 0.6, newton.control = invalid), "Invalid iteration limit")
  expect_error(ExGEL2(z, mu = 0, gamma = 0.6, newton.control = invalid), "Invalid iteration limit")
  expect_error(ctracelr(z, mu0 = 0, mu1 = 1, newton.control = invalid), "Invalid iteration limit")

  rho <- function(theta, data) data - theta
  weights <- matrix(1, length(z), length(z))
  expect_error(SGEL(rho, 0, z, sel.weights = weights, type = "ET", newton.control = invalid), "Invalid iteration limit")
})

test_that("Newton controls distinguish solver tracing from wrapper diagnostics", {
  z <- c(-2, -1, 0.5, 1.5, 3)
  trace <- capture.output(invisible(ET(z, newton.control = list(verbose = TRUE))))
  quiet <- capture.output(invisible(GEL(z, type = "ET", verbose = TRUE, newton.control = list(verbose = FALSE))))
  expect_true(any(grepl("^Iter ", trace)))
  expect_false(any(grepl("^Iter ", quiet)))

  expect_error(ET(z, newton.control = list(itermax = 10L, iters = 5L)), "Unknown newton.control entries")
  expect_error(GEL(z, type = "EuL", newton.control = list(itermax = 10L)), "only verbose")
})

