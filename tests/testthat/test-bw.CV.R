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
  # The search starts from the largest gap. In this sample, the criterion is infinite below it,
  # which leaves only the method without derivatives.
  x <- c(1, 2, 2.6, 3.5, 4.1, 6)
  search <- function(...) bw.CV(..., start.bw = 0.5, try.grid = FALSE, ndeps = 0.01, verbose = TRUE)
  capture.output(messages <- capture_warnings(suppressMessages({
    widened <- search(X, y, kernel = "uniform", same = TRUE)
    edge <- search(x, y, kernel = "epanechnikov")
    tied <- search(1:3, weights = c(9, 9, 9))  # With many ties, the density criterion has no minimum
    bw.CV(x, y, ndeps = 1e6, control = list(parscale = 1:2))  # Two scales for one bandwidth
  })))
  expect_equal(c(widened, tied), 1.001 * c(1.25^4, 1))
  expect_equal(which.min(LSCV(x, y, edge * c(0.95, 1, 1.05), kernel = "epanechnikov")), 2)
  # The second method rescues one search. The warnings state why it cannot rescue the others.
  expect_identical(grepl("no minimum|parscale", messages), c(FALSE, FALSE, TRUE, TRUE, TRUE))
})
