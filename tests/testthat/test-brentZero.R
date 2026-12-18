test_that("brentZero matches uniroot in every extension mode", {
  f <- function(x) 1 - x
  modes <- list(downX = c(9, 10), yes = c(9, 10), left = c(9, 10), right = c(-10, -9),
                lower = c(9, 10), upper = c(-10, -9))
  invisible(capture.output(roots <- vapply(names(modes), function(m) {
    brentZero(f, modes[[m]], extendInt = m, trace = 2)$root
  }, 0)))
  expect_equal(roots, setNames(rep(1, 6), names(modes)), tolerance = 1e-12)
  # The monotonicity hints extend the far end of the bracket towards the root.
  invisible(capture.output(up <- brentZero(function(x) x - 1/3, c(-20, -19), extendInt = "upX", trace = 2)))
  expect_equal(c(up$root, brentZero(function(x) x, c(1, 2), extendInt = "upX")$root,
                 brentZero(function(x) 5 - x, c(1, 2), extendInt = "downX")$root), c(1/3, 0, 5))
  expect_equal(up$root, uniroot(function(x) x - 1/3, c(-20, -19), extendInt = "upX", tol = 1e-10)$root, tolerance = 1e-10)
  expect_equal(unname(unlist(brentZero(function(x) x - 1, c(0, 1)))), c(1, 0, 0, 0, 0, 0))
  expect_identical(brentZero(function(x) 0, c(-1, 1))$estim.prec, 0)
})


test_that("brentZero solves the EL dual equation when the multiplier bracket ends at a pole", {
  # For two observations, the multiplier solving sum z / (1 + lambda z) = 0 is analytical, and the
  # score is infinite where an implied probability becomes infinite. The bracket is shrunk to finite values.
  score <- function(z) function(lambda) sum(z / (1 + lambda * z))
  out <- capture.output(right <- brentZero(score(c(-1, 2)), c(0, 1), trace = 2),
                        left <- brentZero(score(c(-2, 1)), c(-1, 0), trace = 2))
  expect_equal(c(right$root, left$root), c(1/4, -1/4))
  expect_true(any(grepl("Shrinking right", out)) && any(grepl("Shrinking left", out)))

  # If the finite end has the sign of the other end, the bracket is extended again or soft-stopped.
  expect_equal(brentZero(function(x) if (x >= 1) Inf else x - 0.75, c(0, 1))$root, 0.75)
  expect_warning(soft <- brentZero(function(x) if (x >= 1) Inf else x - 100, c(0, 1), maxiter = 3), "step limit")
  tiny <- brentZero(function(x) 1e-200 * (2 - x), c(0, 1), extendInt = "yes")  # The product underflows
  expect_equal(c(soft$exitcode, tiny$exitcode, tiny$root), c(1, 1, 1))
})


test_that("brentZero reports failed extensions and rejects bad inputs", {
  expect_warning(brentZero(function(x) 1/x, c(-2, -1), extendInt = "left", maxiter = 100), "Left-only extension step limit")
  expect_warning(fail <- brentZero(function(x) 1/x, c(-2, -1), extendInt = "downX", maxiter = 100), "Lower extension step limit")
  expect_identical(fail$exitcode, 1L)
  expect_warning(brentZero(function(x) x^2 + 1, c(-4, 5), extendInt = "yes", maxiter = 10), "Extension step limit hit")
  expect_warning(brentZero(function(x) x - 1, c(-20, -19), extendInt = "upX", maxiter = 2), "extension step limit")
  expect_warning(brentZero(function(x) log(x) - 5, c(1, 1000), maxiter = 3), "limit reached, no convergence")

  # Missing values are a barrier for one-sided extension and an error at a supplied endpoint.
  f <- function(x) ifelse(x > -2, NA, x^2 - 1)
  expect_error(brentZero(f, c(-4, 3), extendInt = "right"), "f\\(upper\\) is NA")
  invisible(capture.output(expect_warning(brentZero(f, c(-4, -3), extendInt = "right", maxiter = 10, trace = 2),
                                          "Right-only extension step")))
  invisible(capture.output(expect_warning(brentZero(function(x) ifelse(x < 2, NA, x^2 - 1), c(3, 4), extendInt = "left",
                                                    maxiter = 10, trace = 2), "Left-only extension step")))
  f <- function(x) ifelse(abs(x) < 1, -1/(x-1)/(x+1) - 1000, NA)
  expect_gt(brentZero(f, c(0.8, 0.98), maxiter = 100, extendInt = "right")$init.it, 0)
  expect_gt(brentZero(f, c(0.8, 0.95), maxiter = 100, extendInt = "yes")$init.it, 0)

  expect_error(brentZero(), "is missing, with no")
  expect_error(brentZero(sin), "must be strictly less")
  expect_error(brentZero(sin, interval = 1), "'interval' must be a vector of length 2")
  expect_error(brentZero(function(x) x, c(-1, 1), extendInt = "something"), "Invalid 'extendInt' argument")
  expect_error(brentZero(function(x) c(x, 2*x), c(-1, 1), maxiter = 3), "Expecting a single value")
})


test_that("brentZero never evaluates f at NaN when f is undefined inside the bracket", {
  # The sign change at 0.45 lies in the undefined region; the best finite point is returned with code 2.
  args <- numeric(0)
  f <- function(x) { args <<- c(args, x); ifelse(x > 0.4 & x < 0.55, NaN, x - 0.45) }
  r <- suppressWarnings(brentZero(f, c(0, 1)))
  expect_false(anyNA(args))
  expect_true(r$exitcode == 2L && r$root > 0.35 && r$root < 0.6)
})
