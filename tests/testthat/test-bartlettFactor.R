test_that("the factor has the known values for Bernoulli samples and simplices", {
  p <- c(0.5, 0.25, 0.1)
  expect_equal(vapply(p, function(p) bartlettFactor(0:1, c(1 - p, p), bias.adj = FALSE), 0),
               (1 / (p * (1 - p)) - 1) / 6)
  # After whitening, any q + 1 points with equal counts form a regular simplex, for which b = (q + 2) / 6.
  X <- rbind(c(1, 0, 2), c(4, 1, 0), c(-1, 3, 1), c(0, 0, 0))
  expect_equal(bartlettFactor(X, bias.adj = FALSE), 5 / 6, ignore_attr = TRUE)
})

test_that("the adjusted factor uses the published moments, counts replications, and stays within its bounds", {
  # The table of Liu & Chen (2010, p. 1349), evaluated in rational arithmetic. The columns are uncorrelated.
  a <- c(-1, -1, 2, 2)
  b <- c(-1, 2, -1, 2)
  expect_equal(c(bartlettFactor(c(-2:1, 3, 4), c(1, 2, 4, 2, 1, 1)),
                 attr(bartlettFactor(cbind(a, 3 * b, 5 * a * b), c(4, 2, 2, 1)), "components")),
               c(1.8539362129, 2.3858838964, 1.1282832901))

  x <- c(-2, -1, 0, 0, 1, 3, 4)
  ct <- c(1, 2, 3, 1, 2, 1, 1)
  X <- cbind(x, x^2, c(1, 0, 2, -1, 3, 0, 1))
  expect_equal(list(bartlettFactor(5 - 3 * (x - weighted.mean(x, ct)), ct), bartlettFactor(7 + X, ct)),
               list(bartlettFactor(rep(x, ct)), bartlettFactor(X[rep(1:7, ct), ])))

  # The third moments of a symmetric sample vanish, so the adjusted b2 is truncated at zero.
  h <- rbind(c(1, 2), c(2, -1), c(-1, 3), c(3, 1), c(0.5, -2))
  b <- attributes(bartlettFactor(rbind(h, -h)))
  expect_equal(c(b$components[2], b$b2.truncated), c(0, 1))

  # Small samples fall back to the unadjusted estimate.
  expect_warning(b <- bartlettFactor(c(-1, -1, 0, 1, 1)), "below its theoretical minimum")
  expect_equal(b, 0.625, ignore_attr = TRUE)
  expect_warning(bartlettFactor(rbind(diag(2), -diag(2), 1, -1)), "admissible range")
  expect_warning(bartlettFactor(1:3 - 2, centre = FALSE), "requires n > 4")
  expect_error(bartlettFactor(1:5, -1:3), "non-negative finite")
  expect_error(bartlettFactor(cbind(1:5, 6:2)), "rank-deficient")
})
