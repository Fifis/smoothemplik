test_that("brentMin finds the minimum to machine precision and handles bad inputs", {
  f <- function(x) (x - 1/3)^2
  xmin <- brentMin(f, c(0, 1), tol = 0.0001)
  expect_lt(abs(xmin$root - 1/3), 16*.Machine$double.eps)
  expect_lt(abs(xmin$f.root), 16*.Machine$double.eps)
  invisible(capture.output(traced <- brentMin(f, c(-20, -20+1e-4), trace = 2)))
  expect_gt(traced$iter, 8)
  # No number lies between these limits, so the precision is unknown, also at the iteration limit.
  narrow <- brentMin(f, c(1, 1 + 2^-52))
  expect_warning(stopped <- brentMin(f, c(1, 1 + 2^-52), maxiter = 0), "Maximum iteration limit")
  expect_equal(narrow[c("root", "estim.prec")], list(root = 1, estim.prec = NA_real_))

  expect_error(brentMin(), "is missing, with no")
  expect_error(brentMin(sin), "must be strictly less")
  expect_error(brentMin(sin, 1), "must be a vector of length 2")
  expect_error(brentMin(function(x) -cos(x), c(-0.5, 0.4), tol = -1), "must be > 0 and finite")
  for (bad in list(NULL, NA, numeric(0)))
    suppressWarnings(expect_warning(brentMin(function(x) bad, c(-0.5, 0.4), maxiter = 1), "Function returned"))
})
