test_that("tlog is the Taylor polynomial of log and its derivatives", {
  x <- seq(1.5, 3.5, 0.1)
  expect_equal(tlog(x, a = 2, k = 1), x/2 - 1 + log(2), tolerance = 1e-15)
  # The second derivative of log is -1/x^2; derivatives beyond the order vanish.
  expect_equal(tlog(x, a = 3, k = 5, d = 2), -1/9 + 2*(x-3)/27 - 1/27*(x-3)^2 + 4/243*(x-3)^3, tolerance = 1e-15)
  expect_identical(tlog(x, a = 2, k = 2, d = 3), rep(0, length(x)))
  expect_error(tlog(1:3, a = 1:2), "'a' must be either length 1")
  expect_error(tlog(1, k = -1), "must be non-negative integer")
  expect_error(logTaylor(1, der = -1, order = NA), "must be non-negative")
})


test_that("Owen's pseudo-logarithm is log between the thresholds and its Taylor polynomial outside", {
  x <- seq(0.05, 3, length.out = 60)
  lower <- 0.2
  upper <- 2
  inside <- x >= lower & x <= upper
  fit <- logTaylor(x, lower = lower, upper = upper, der = 0:2, order = 4)
  plain <- cbind(log(x), 1 / x, -1 / x^2)
  expected <- vapply(0:2, function(d) {
    ifelse(inside, plain[, d + 1L], tlog(x, a = ifelse(x < lower, lower, upper), k = 4, d = d))
  }, numeric(length(x)))
  expect_equal(fit, expected)
  # Without an order it is the logarithm, for any number of derivative orders; the default lower threshold is 1/n.
  expect_identical(logTaylor(1:3, der = 1, order = NA), 1 / (1:3))
  expect_equal(logTaylor(x, der = 0:2, order = NA), plain)
  default <- logTaylor(seq(0.05, 0.95, length.out = 9))
  expect_identical(default[-1], log(seq(0.05, 0.95, length.out = 9))[-1])
  expect_gt(default[1], log(0.05))

  expect_error(logTaylor(1:3, lower = c(0.1, 0.2), upper = 1:3), "must have the same length")
  expect_error(logTaylor(1:3, lower = 2, upper = 1), "Thresholds not ordered")
  expect_error(logTaylor(1:3, lower = 0.1, der = -1), "derivative orders must be non-negative")
})
