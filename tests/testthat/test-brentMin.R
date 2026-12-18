test_that("brentMin finds the minimum to machine precision and handles bad inputs", {
  f <- function(x) (x - 1/3)^2
  xmin <- brentMin(f, c(0, 1), tol = 0.0001)
  expect_lt(abs(xmin$root - 1/3), 16*.Machine$double.eps)
  expect_lt(abs(xmin$f.root), 16*.Machine$double.eps)
  invisible(capture.output(traced <- brentMin(f, c(-20, -20+1e-4), trace = 2)))
  expect_gt(traced$iter, 8)

  expect_error(brentMin(), "is missing, with no")
  expect_error(brentMin(sin), "must be strictly less")
  expect_error(brentMin(sin, 1), "must be a vector of length 2")
  expect_error(brentMin(function(x) -cos(x), c(-0.5, 0.4), tol = -1), "must be > 0 and finite")
  for (bad in list(NULL, NA, numeric(0)))
    suppressWarnings(expect_warning(brentMin(function(x) bad, c(-0.5, 0.4), maxiter = 1), "Function returned"))
})
