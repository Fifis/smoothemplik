test_that("input validation for ET", {
  z <- c(-1, 1, 2, 3)

  expect_error(ET(z, ct = 1), "length of ct")
  expect_error(ET(z, mu = c(0, 0)), "length of mu")
  expect_error(ET(z, lambda.init = c(0, 0)), "length of lambda.init")
  expect_error(ET(z, ct = c(-1, 2, 3, 4)), "Negative weights")
  expect_error(ET(c(-1, NA)), "Non-finite centred observations")
  expect_error(ET(z, lambda.init = Inf), "Non-finite starting lambdas")
  expect_error(ET(z, newton.control = list(itermax = 0)), "Invalid iteration limit")

  # Negative counts must not reach the optimiser even if allowed in R
  expect_error( ET(z, ct = c(-1, 2, 3, 4), weight.control = list(allow.negative = TRUE)), "strictly positive weights")
})


test_that("ET agrees with the analytical solution for two observations", {
  z <- c(-1, 1)
  ct <- c(3, 1)
  mu <- 0.25
  N <- sum(ct)
  w <- ct/N

  p <- c(1-mu, 1+mu)/2
  lam <- log(p[2]*w[1]/(p[1]*w[2]))/2
  ll <- -N*sum(p*log(p/w))

  a <- ET(z, mu = mu, ct = ct, return.weights = TRUE, deriv = TRUE)

  expect_equal(a[c("exitcode", "lam", "wts", "logelr", "deriv")],
               list(exitcode = 0L, lam = lam, wts = p, logelr = ll, deriv = c(-N*lam, -N/(1-mu^2))),
               tolerance = 1e-10)
  expect_lt(a$gradnorm, 1e-10)

  # Reject inferior or numerically inadmissible starting values
  for (lam0 in c(-1000, .Machine$double.xmax)) {
    b <- ET(z, mu = mu, ct = ct, lambda.init = lam0)
    expect_equal(b[c("exitcode", "lam", "logelr", "wts", "deriv")],
      list(exitcode = 0L, lam = lam, logelr = ll, wts = NULL, deriv = NULL))
  }

  # Zero discrepancy and zero radial direction at the sample mean
  b <- ET(z, return.weights = TRUE, deriv = TRUE)
  expect_equal(b[c("exitcode", "lam", "logelr", "wts", "deriv")],
    list(exitcode = 0L, lam = 0, logelr = 0, wts = c(0.5, 0.5), deriv = c(0, 0)))

  # Simultaneous underflow of normalised counts and overflow of exp()
  ct <- c(1e200, 1e-200)
  mu <- -0.75
  p <- c(1-mu, 1+mu)/2
  logw <- log(ct) - log(sum(ct))
  lam <- (log(p[2]/p[1]) + logw[1] - logw[2])/2

  b <- ET(z, mu = mu, ct = ct, lambda.init = lam,
          return.weights = TRUE, weight.control = list(tolerance = 0))
  expect_equal(
    list(exitcode = b$exitcode, wts = b$wts, logelr = b$logelr/sum(ct)),
    list(exitcode = 0L, wts = p, logelr = -sum(p*(log(p)-logw))),
    tolerance = 1e-10
  )
})


test_that("Multi-variate ET satisfies theoretical invariance properties", {
  z0 <- as.matrix(expand.grid(x = c(-1, 1), y = c(-1, 1)))
  rownames(z0) <- NULL
  ct0 <- c(6, 2, 3, 1)
  N <- sum(ct0)
  w <- ct0/N

  # Known analytical solution with independent coordinates
  p <- rep(0.25, 4)
  lam <- log(c(3, 2))/2
  ll <- -N*sum(p*log(p/w))
  v <- -drop(crossprod(z0, w))
  v <- v/sqrt(sum(v^2))
  dd <- c(-N*sum(lam*v), -N)

  # Test truncation, data-frame conversion and restoration of names
  z <- rbind(z0, c(10, 10), c(-10, -10))
  rownames(z) <- letters[1:6]
  ct <- c(ct0, 0, 1e-12)

  expect_warning(invisible(capture.output(
      a <- ET(as.data.frame(z), ct = ct, return.weights = TRUE, deriv = TRUE, newton.control = list(verbose = TRUE))
    )), "[Cc]ounts closer to 0")

  expect_equal(a[c("exitcode", "lam", "wts", "logelr", "deriv")],
    list(exitcode = 0L, lam = lam, wts = setNames(c(p, 0, 0), rownames(z)), logelr = ll, deriv = dd))

  # Primal-dual equality
  p <- unname(a$wts[1:4])
  expect_equal(a$logelr, N*log(sum(w*exp(drop(z0 %*% a$lam)))))

  # Pythagorean identity of the KL projection
  q <- c(0.4, 0.1, 0.1, 0.4)
  expect_equal(sum(q*log(q/w)), sum(q*log(q/p)) + sum(p*log(p/w)))

  # Count scaling and normalisation
  for (s in c(1/N, 7)) {
    b <- if (s < 1) {
      ET(z0, ct = ct0, return.weights = TRUE, deriv = TRUE,
         weight.control = list(renormalise = TRUE))
    } else {
      ET(z0, ct = s*ct0, return.weights = TRUE, deriv = TRUE)
    }

    expect_equal(b[c("exitcode", "lam", "wts", "logelr", "deriv")],
      list(exitcode = 0L, lam = a$lam, wts = p, logelr = s*a$logelr, deriv = s*a$deriv))
  }

  # Integer counts are equivalent to replicated observations
  idx <- rep(seq_len(nrow(z0)), ct0)
  b <- ET(z0[idx, , drop = FALSE], return.weights = TRUE)

  expect_equal(
    list(exitcode = b$exitcode, lam = b$lam, logelr = b$logelr,
         wts = as.numeric(rowsum(b$wts, idx))),
    list(exitcode = 0L, lam = a$lam, logelr = a$logelr, wts = p)
  )

  # Invariance to nonsingular affine transformations of the moments
  A <- matrix(c(2, 1, 0, 3), ncol = 2)
  mu <- c(3, -2)
  b <- ET(sweep(z0 %*% A, 2, mu, "+"), mu = mu, ct = ct0, return.weights = TRUE)

  expect_equal(b[c("exitcode", "lam", "logelr", "wts")],
    list(exitcode = 0L, lam = drop(solve(A, a$lam)), logelr = a$logelr, wts = p))
})


test_that("ET handles unsuccessful convergence and singular covariance matrices", {
  z <- c(-1, 1)
  ct <- c(3, 1)
  mu <- 0.25

  # Insufficient iteration budget
  a <- ET(z, mu = mu, ct = ct, newton.control = list(itermax = 1L), deriv = TRUE)
  expect_equal(a[c("exitcode", "iter", "logelr", "deriv")],
    list(exitcode = 1L, iter = 1L, logelr = -Inf, deriv = rep(NA_real_, 2)))

  # Optimiser declares convergence before satisfying the moments
  a <- ET(z, mu = mu, ct = ct, newton.control = list(ftol = 1), deriv = TRUE)
  expect_equal(a[c("exitcode", "logelr", "deriv")],
    list(exitcode = 3L, logelr = -Inf, deriv = rep(NA_real_, 2)))

  # Convex-hull violation
  a <- ET(z, mu = 2, ct = ct, newton.control = list(itermax = 10L))
  expect_true(a$exitcode > 0L && a$logelr == -Inf)

  # Redundant moment restriction: probabilities are still identified
  p <- c(1-mu, 1+mu)/2
  lam <- log(5)/2
  expect_warning(capture.output(a <- ET(cbind(z, 0), mu = c(mu, 0), ct = ct, lambda.init = c(lam, 0), return.weights = TRUE,
                                        deriv = TRUE, newton.control = list(verbose = TRUE))), "second directional derivative")

  expect_equal(a[c("exitcode", "logelr", "wts", "deriv")],
    list(exitcode = 0L, logelr = -sum(ct)*sum(p*log(p/(ct/sum(ct)))), wts = p, deriv = c(-sum(ct)*lam, NA_real_))
  )
})
