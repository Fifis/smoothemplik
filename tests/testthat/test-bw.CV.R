test_that("bw.CV minimises the cross-validation criterion from any start", {
  set.seed(1)
  x <- sort(rnorm(25, sd = 2))
  y <- 1 + 0.1*x + sin(x) + rnorm(25)
  w <- 1 + runif(25, 0, 2)
  b <- bw.CV(x, y, w, attach.attributes = TRUE)
  expect_equal(attr(b, "optim")$convergence, 0)
  expect_equal(b, optimise(function(h) LSCV(x, y, h, weights = w), c(0.1, 1))$minimum, tolerance = 1e-2, ignore_attr = TRUE)
  # Starting below the step size, the search first widens the bandwidth
  invisible(capture.output(b0 <- suppressMessages(suppressWarnings(bw.CV(x, y, w, start.bw = 1e-6, try.grid = FALSE, verbose = TRUE))), type = "output"))
  expect_equal(b0, b, tolerance = 1e-2, ignore_attr = TRUE)
  expect_equal(bw.CV(x), optimise(function(h) DCV(x, h), c(0.2, 5))$minimum, tolerance = 1e-2)
  X <- cbind(x, runif(25))
  expect_equal(bw.CV(X, y, same = TRUE, try.grid = FALSE, tol = 1e-3),
               suppressWarnings(optimise(function(h) LSCV(X, y, h, same = TRUE), c(0.05, 3)))$minimum, tolerance = 1e-2, ignore_attr = TRUE)
})
