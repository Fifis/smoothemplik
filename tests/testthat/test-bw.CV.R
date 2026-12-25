test_that("bw.CV finds a local minimum of the cross-validation criterion", {
  x <- c(-3, -2.2, -1.4, -0.5, 0.1, 0.9, 1.5, 2.4)
  w <- c(2, 1, 1, 3, 1, 1, 2, 1)
  capture.output(bw <- suppressMessages(bw.CV(x, weights = w, tol = 0.001, verbose = TRUE, attach.attributes = TRUE)))
  # The criterion is higher on both sides of the chosen bandwidth.
  expect_equal(c(which.min(DCV(x, bw * c(0.9, 1, 1.1), w)), attr(bw, "optim")$convergence), c(2, 0))
})

test_that("bw.CV widens a bandwidth that is too small and returns a usable one if the search fails", {
  # With a uniform kernel, a point without neighbours makes the criterion infinite.
  # Here, every point has one only from the bandwidth 2 on.
  X <- cbind(1:6, c(1, 6, 2, 5, 3, 4))
  y <- c(2, 1, 4, 3, 6, 5)
  search <- function(...) bw.CV(..., kernel = "uniform", start.bw = 0.5, try.grid = FALSE, verbose = TRUE)
  capture.output(widened <- suppressMessages(search(X, y, same = TRUE)))
  expect_equal(widened, 1.001 * 1.25^4)  # The search starts from the largest gap
  # Without the second coordinate, the criterion is infinite on one side of the start.
  capture.output(messages <- capture_warnings(edge <- search(1:6, y, ndeps = 0.01)))
  expect_match(messages, "gradient could not be computed", all = FALSE)
  expect_lte(LSCV(1:6, y, edge, kernel = "uniform"), LSCV(1:6, y, 1.001, kernel = "uniform"))
  suppressWarnings(expect_warning(bw.CV(1:6, y, start.bw = 1, ndeps = 1e6), "Generic optimiser error"))
})
