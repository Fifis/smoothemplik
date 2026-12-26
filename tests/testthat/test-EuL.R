test_that("EuL is the Hotelling statistic on the scale of EL", {
  z <- cbind(c(1.2, -0.4, 0.3, 2.1, -1.5, 0.8), c(0.5, 1.9, 0.2, 1.1, 3.2, 0.7))
  ct <- c(1, 2, 1, 3, 1, 2)
  mu <- c(3e4, 0.8)
  distance <- function(covariance) {
    -5 * drop(crossprod(solve(covariance, colSums(ct * z) / 10 - mu), colSums(ct * z) / 10 - mu))
  }
  # The counts determine the mean, and the variance weights, equal by default, the covariance matrix.
  # The criterion does not change if the moments are nearly collinear or partly redundant.
  collinear <- cbind(1:0, c(1, 1e-5))
  redundant <- cbind(diag(2), 1, 0)
  expect_equal(c(EuL(z %*% collinear, mu %*% collinear, ct)$logelr,
                 EuL(z %*% redundant, mu %*% redundant, ct, vt = ct)$logelr),
               c(distance(cov(z) * 5 / 6), distance(cov.wt(z, ct / 10, method = "ML")$cov)))
  # Counts that serve as both kinds of weights are equivalent to replication.
  fit <- EuL(z[rep(1:6, ct), ], mu, weight.control = list(renormalise = TRUE))
  expect_equal(c(10 * fit$logelr, fit$lam), unlist(GEL(z, ct, mu, type = "CR", gamma = 1)[c("logelr", "lam")]),
               ignore_attr = TRUE)
  # Signed counts are admissible: the probabilities satisfy both constraints.
  fit <- EuL(cbind(c(a = 1, b = 2, c = 3, d = 4, e = 5, f = 6)), mu = 3, ct = c(1, 1, 1, 1, 1, -0.9),
             return.weights = TRUE)
  expect_equal(c(sum(fit$wts), sum(fit$wts * 1:6), fit$f.root), c(1, 3, 0))
  expect_named(fit$wts, letters[1:6])
})

test_that("EuL reports degenerate samples and rejects invalid ones", {
  expect_equal(c(EuL(rep(2, 3), mu = 2)$exitcode, EuL(matrix(1:2, nrow = 1))$exitcode, EuL(cbind(1:4, 2:5))$exitcode,
                 EuL(-4:3, mu = 1e200)$exitcode), 0:3)
  a <- -4:4
  expect_error(EuL(c(a, NA)), "Non-finite observations")
  expect_error(EuL(a, mu = 1:2), "length of mu")
  expect_error(EuL(a, vt = 1 / a), "Non-finite weights")
  expect_warning(EuL(1:10, mu = pi, vt = c(9:1, 1e-12), newton.control = list(verbose = TRUE)),
                 "replaced with 0[.]$")
})
