test_that("ExGEL1 is the exact log-ratio between the splice points and its Taylor parabolas beyond them", {
  z <- c(1, 4, 5, 5, 6, 6)
  ct <- 1:6
  mu <- c(0, 2, 2.6, 4, 5.4, 5.6, 7)
  exact <- function(mu) sapply(mu, function(m) EL0(z, m, ct)$logelr)
  fit <- ExGEL1(z, mu, ct = ct, exgel.control = list(xlim = c(5.5, 2.5)))  # In any order
  left <- function(x) sum(attr(fit, "parabola.left") * c(x^2, x, 1))
  right <- function(x) sum(attr(fit, "parabola.right") * c(x^2, x, 1))
  expect_equal(as.numeric(fit), c(left(0), left(2), exact(mu[3:5]), right(5.6), right(7)))
  h <- 1e-3
  expect_equal(c(left(2.5 - h), left(2.5), right(5.5), right(5.5 + h)), exact(c(2.5 - h, 2.5, 5.5, 5.5 + h)),
               tolerance = 1e-7)

  # Both EL solvers give the same continuation, and a cut-off level fixes the splice points.
  expect_equal(ExGEL1(z, mu, ct = ct, type = "EL1", exgel.control = NULL), ExGEL1(z, mu, ct = ct, type = "EL0"),
               tolerance = 1e-7)
  xlim <- attr(ExGEL1(z, c(0, 7), ct = ct, exgel.control = list(fmax = 5)), "xlim")
  expect_equal(-2 * exact(xlim), c(5, 5))
  expect_equal(attr(ExGEL1(z, 7, ct = ct, exgel.control = list(fmax = 5)), "xlim"),
               c(-Inf, xlim[2]))  # One side is enough here
})

test_that("the parabola helpers interpolate and reject degenerate abscissae", {
  expect_equal(list(getParabola(3, 23, 15, 4), getParabola3(c(-2, 1, 2), c(-2, 1, 10))), rep(list(c(2, 3, -4)), 2))
  expect_identical(list(getParabola(NA, 1, 1, 1), getParabola3(c(-1, 0, NA), 1:3)), rep(list(rep(NA_real_, 3)), 2))
  expect_error(getParabola3(c(0, 0, 1), 1:3), "must be distinct")
  expect_warning(getParabola3(c(0, 1e-9, 2e-9), c(0, 1, 3)), "Poor quality")
})
