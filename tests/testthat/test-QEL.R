test_that("QEL has the analytical fit of two observations inside and outside the hull", {
  z <- c(-1, 1)
  ct <- c(3, 1)
  loss <- function(y) y^2 / 2 - y^3 / 3 + y^4 / 4
  for (mu in c(0.25, 3)) {
    p <- c(1 - mu, 1 + mu) / 2
    y <- 4 * p / ct - 1
    fit <- QEL(z, mu, ct, return.weights = TRUE, deriv = TRUE)
    # The fitted masses satisfy loss'(y) = -(eta + lam * (z - mu)), and the ray points right.
    slope <- y - y^2 + y^3
    expect_equal(fit[c("exitcode", "wts", "logelr", "lam", "eta", "deriv")],
                 list(exitcode = 0L, wts = p, logelr = -sum(ct * loss(y)), lam = -diff(slope) / 2,
                      eta = -mean(slope) - diff(slope) / 2 * mu,
                      deriv = c(-2 * diff(slope), -4 * sum((1 - 2 * y + 3 * y^2) / ct))))
  }
  # Dual terms of order N once left an error of order eps * N. A ratio keeps the comparison relative.
  expect_equal(QEL(z, mu = 1e-5)$logelr / (-1e-10 - 1e-20 / 2), 1)
})

test_that("QEL outside the hull is invariant to replication and affine maps and does not depend on the start", {
  z <- rbind(a = c(-1, -1), b = c(1, -1), c = c(-1, 1), d = c(1, 1), e = c(9, -9))
  ct <- c(6, 2, 3, 1, 0)
  mu <- c(1.5, -0.2)
  fit <- QEL(as.data.frame(z), mu, ct, return.weights = TRUE)
  expect_equal(list(names(fit$wts), fit$wts[["e"]], c(sum(fit$wts), colSums(fit$wts * z)), any(fit$wts < 0)),
               list(letters[1:5], 0, c(1, mu), TRUE))
  A <- matrix(c(2e4, -1, 1, 3e-4), 2)
  moved <- QEL(5 + z[rep(1:5, ct), ] %*% A, drop(5 + mu %*% A), weight.control = list(renormalise = TRUE),
               lambda.init = c(1e6, -1e6))
  expect_equal(c(12 * moved$logelr, moved$eta, A %*% moved$lam), c(fit$logelr, fit$eta, fit$lam), tolerance = 1e-7)

  # Differentiate the score along the ray from the weighted mean.
  ray <- mu - colSums(ct * z) / 12
  ray <- ray / sqrt(sum(ray^2))
  score <- sapply(c(-1, 0, 1) / 1000, function(h) QEL(z, mu + h * ray, ct, lambda.init = fit$lam)$logelr)
  expect_equal(QEL(z, mu, ct, deriv = TRUE)$deriv, c(diff(score[c(1, 3)]) * 500, sum(score * c(1, -2, 1)) * 1e6),
               tolerance = 1e-5)
})

test_that("QEL approaches EL near the mean and grows as the fourth power far from it", {
  z <- c(0.2, 0.5, 0.9, 1.4, 2.3, 3.8)
  # The losses share four derivatives at the mean, so the difference is of the fifth order.
  h <- c(0.04, 0.02, 0.01)
  gap <- sapply(mean(z) + h, function(mu) QEL(z, mu)$logelr - EL1(z, mu)$logelr)
  far <- sapply(c(1e3, 2e3), function(mu) QEL(z, mu)$logelr)
  expect_equal(log2(c(gap[-3] / gap[-1], far[2] / far[1])), c(5, 5, 4), tolerance = 0.1)
})

test_that("QEL reports unfinished, unverified, and unidentified fits", {
  z <- c(-1, 1, 2, 3)
  # A premature stop, an overflow, and the iteration limit of both solvers
  fits <- list(QEL(z, 2, newton.control = list(ftol = 1), deriv = TRUE),
               QEL(z, 1e200, deriv = TRUE, return.weights = TRUE),
               QEL(z, 2, newton.control = list(itermax = 1), deriv = TRUE),
               QEL(z, 2, upper = 5, newton.control = list(itermax = 1), deriv = TRUE))
  failed <- function(code) list(exitcode = code, logelr = -Inf, deriv = c(NA_real_, NA))
  expect_equal(c(lapply(fits, "[", c("exitcode", "logelr", "deriv")), fits[[4]][c("lam", "eta")]),
               c(lapply(c(3L, 3L, 1L, 1L), failed), lam = NA_real_, eta = NA_real_))
  capture.output(expect_warning(QEL(cbind(z, 2 * z), c(1, 2), deriv = TRUE, newton.control = list(verbose = TRUE)),
                                "second directional derivative"))
  expect_error(QEL(z, shift = 0.1), "Non-zero shift")
})
