test_that("brentZero extends the bracket in every mode and agrees with uniroot", {
  down <- function(x) 1 - x
  root <- function(f, interval, extendInt) brentZero(f, interval, extendInt = extendInt, trace = 2)$root
  capture.output(roots <- c(root(down, c(9, 10), "yes"), root(down, c(9, 10), "left"), root(down, c(9, 10), "lower"),
                            root(down, c(9, 10), "downX"),
                            root(down, c(-10, -9), "right"), root(down, c(-10, -9), "upper"),
                            root(function(x) x - 1, c(-20, -19), "upX")))
  expect_equal(roots, rep(1, 7))
  expect_equal(c(brentZero(function(x) 5 - x, c(1, 2), extendInt = "downX")$root,
                 brentZero(function(x) x, c(1, 2), extendInt = "upX")$root), c(5, 0))
  expect_equal(brentZero(function(x) x^3 - 2 * x - 5, lower = 2, upper = 3)$root,
               uniroot(function(x) x^3 - 2 * x - 5, c(2, 3), tol = 1e-12)$root)
  # A root at an end of the interval needs no iterations.
  expect_equal(unlist(brentZero(function(x) x - 1, c(0, 1)), use.names = FALSE), c(1, 0, 0, 0, 0, 0))
})

test_that("a bracket that ends at a pole is shrunk, and extended again if it loses the sign change", {
  # The multiplier of EL for two observations is known, and the score is infinite at the ends of its range.
  score <- function(z) function(lambda) sum(z / (1 + lambda * z))
  output <- capture.output(roots <- c(brentZero(score(c(-1, 2)), c(0, 1), trace = 2)$root,
                                      brentZero(score(c(-2, 1)), c(-1, 0), trace = 2)$root,
                                      brentZero(function(x) if (x >= 1) Inf else x - 0.75, c(0, 1))$root))
  expect_equal(roots, c(1/4, -1/4, 3/4))
  expect_true(any(grepl("Shrinking right", output)) && any(grepl("Shrinking left", output)))
})

test_that("extensions respect the domain of the function", {
  expect_equal(brentZero(function(x) if (abs(x) < 1) 1 / (1 - x^2) - 1000 else NA, c(0.8, 0.95),
                         extendInt = "yes")$root, sqrt(0.999))
  # The domain ends at 1.01 and has a hole around 1.005. The root lies between them.
  f <- function(x) if (abs(x - 1.005) < 1e-4 || x >= 1.01) NaN else x - 1.008
  capture.output(roots <- c(brentZero(f, c(0.5, 1), extendInt = "right", trace = 2)$root,
                            brentZero(function(x) f(-x), c(-1, -0.5), extendInt = "left", trace = 2)$root))
  expect_equal(roots, c(1.008, -1.008))
  # Without a root, the closest point to the end of the domain is returned.
  g <- function(x) if (x >= 1.01) NaN else x - 2
  ends <- list(brentZero(g, c(0.5, 1), extendInt = "right"),
               brentZero(function(x) g(-x), c(-1, -0.5), extendInt = "left"))
  expect_equal(unlist(lapply(ends, "[", c("root", "exitcode")), use.names = FALSE), c(1.01, 1, -1.01, 1))
})

test_that("brentZero stops softly at its best point and explains why", {
  messages <- capture_warnings(stops <- list(
    brentZero(function(x) 2 - x, c(0, 1), extendInt = "left", maxiter = 9),
    brentZero(function(x) x - 2, c(-1, 0), extendInt = "left", maxiter = 9),
    brentZero(function(x) x, c(1, 2), extendInt = "right", maxiter = 9),
    brentZero(function(x) -1 / x, c(1, 2), extendInt = "right", maxiter = 9),
    brentZero(function(x) 1 / x, c(-2, -1), extendInt = "downX", maxiter = 9),
    brentZero(function(x) x - 1, c(-20, -19), extendInt = "upX", maxiter = 2),
    brentZero(function(x) x^2 + 1, c(-4, 5), extendInt = "yes", maxiter = 9),
    brentZero(function(x) if (x >= 1) Inf else x - 100, c(0, 1), maxiter = 3)))
  expect_equal(sub(" extension.*", "", messages, ignore.case = TRUE)[1:6],
               c("Left-only", "Left-only", "Right-only", "Right-only", "Lower", "Upper"))
  expect_equal(sapply(stops, "[[", "exitcode"), rep(1, 8))
  expect_equal(sapply(stops[1:3], "[[", "root"), c(1, 0, 1))
  expect_warning(slow <- brentZero(function(x) log(x) - 5, c(1, 1000), maxiter = 3), "limit reached, no convergence")

  # The sign changes at 0.45, where the function is undefined. It must not be evaluated at NaN.
  undefined <- brentZero(function(x) { stopifnot(!is.nan(x)); if (x > 0.4 && x < 0.55) NaN else x - 0.45 }, c(0, 1))
  expect_true(undefined$exitcode == 2 && undefined$root > 0.35 && undefined$root < 0.6)
  expect_error(brentZero(sin, 1), "'interval' must be a vector of length 2")
})
