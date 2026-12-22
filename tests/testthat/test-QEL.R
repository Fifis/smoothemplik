test_that("QEL agrees with the analytical two-observation fit inside and outside the hull", {
  z <- c(-1, 1)
  ct <- c(3, 1)
  N <- sum(ct)
  dphi <- function(x) (x - 1)^3 - (x - 1)^2 + (x - 1) - 1
  d2phi <- function(x) 1 - 2 * (x - 1) + 3 * (x - 1)^2
  phi <- function(x) -((x - 1) - (x - 1)^2 / 2 + (x - 1)^3 / 3 - (x - 1)^4 / 4)

  # With two support points the constraints determine the probabilities; u_i = 1 + eta + lam * (z_i - mu).
  for (mu in c(0.25, 3)) {
    p <- c(1 - mu, 1 + mu) / 2
    x <- N * p / ct
    u <- -dphi(x)
    lam <- (u[2] - u[1]) / 2
    fit <- QEL(z, mu = mu, ct = ct, return.weights = TRUE, deriv = TRUE)
    expect_equal(fit[c("exitcode", "logelr", "lam", "eta", "wts", "deriv")],
                 list(exitcode = 0L, logelr = -sum(ct * phi(x)), lam = lam, eta = (u[1] + u[2]) / 2 - 1 + lam * mu,
                      wts = p, deriv = c(N * lam, -N^2 / 4 * sum(d2phi(x) / ct))), tolerance = 1e-10)
  }

  # Outside the hull, EL is infinite; at the weighted mean, both multipliers and the radial direction vanish.
  expect_identical(EL1(z, mu = 3, ct = ct)$logelr, -Inf)
  centred <- QEL(z, mu = -0.5, ct = ct, return.weights = TRUE, deriv = TRUE)
  expect_equal(centred[c("exitcode", "logelr", "lam", "eta", "wts", "deriv")],
               list(exitcode = 0L, logelr = 0, lam = 0, eta = 0, wts = ct / N, deriv = c(0, 0)), tolerance = 1e-12)
})


test_that("multivariate QEL outside the hull: book-keeping, invariance, and derivatives", {
  z <- rbind(c(-1, -1), c(1, -1), c(-1, 1), c(1, 1), c(10, -10))
  rownames(z) <- letters[1:5]
  ct <- c(6, 2, 3, 1, 0)
  N <- sum(ct)
  mu <- c(1.5, -0.2)  # Outside the hull of the retained corners
  fit <- QEL(as.data.frame(z), mu, ct, return.weights = TRUE, deriv = TRUE)

  # Names and the zero-count observation are restored; the constraints hold with some negative probabilities.
  expect_equal(list(fit$exitcode, names(fit$wts), fit$wts[[5]], c(sum(fit$wts), crossprod(fit$wts, z)), any(fit$wts < 0)),
               list(0L, letters[1:5], 0, c(1, mu), TRUE), tolerance = 1e-10)

  ray <- mu - drop(crossprod(ct / N, z))
  ray <- ray / sqrt(sum(ray^2))
  step <- 1e-4
  edge <- vapply(c(-step, step), function(h) QEL(z, mu + h * ray, ct)$logelr, numeric(1L))
  expect_equal(fit$deriv, c(diff(edge) / (2 * step), (sum(edge) - 2 * fit$logelr) / step^2), tolerance = 1e-6)

  # An affine change of coordinates with re-normalised counts leaves eta and the probabilities intact
  # and divides log-QELR by N; integer counts are equivalent to replicated observations.
  A <- matrix(c(2e4, 1, -1, 3e-4), 2)
  b <- c(5, -7)
  moved <- QEL(z %*% t(A) + rep(b, each = 5), drop(A %*% mu + b), ct, return.weights = TRUE,
               weight.control = list(renormalise = TRUE))
  expect_equal(moved[c("exitcode", "logelr", "eta", "wts")],
               list(exitcode = 0L, logelr = fit$logelr / N, eta = fit$eta, wts = fit$wts), tolerance = 1e-8)
  expect_equal(QEL(z[rep(1:5, ct), ], mu)$logelr, fit$logelr, tolerance = 1e-10)

  # A warm start is kept and an absurd one is discarded; both reach the same solution.
  starts <- vapply(list(fit$lam, c(1e6, -1e6)), function(l) QEL(z, mu, ct, lambda.init = l)$logelr, numeric(1L))
  expect_equal(starts, rep(fit$logelr, 2), tolerance = 1e-10)
})


test_that("QEL shares the local behaviour of EL, but not its convex-hull restriction", {
  set.seed(2)
  z <- rexp(30)
  m <- mean(z)

  # phi matches -log(x) up to the fourth derivative at 1, so log-QELR - log-ELR = O(h^5).
  h <- c(0.04, 0.02, 0.01)
  dif <- vapply(h, function(hh) QEL(z, m + hh)$logelr - EL1(z, m + hh)$logelr, numeric(1L))
  expect_true(all(abs(log2(dif[-3] / dif[-1]) - 5) < 0.5))
  q <- QEL(z, m + 0.01, return.weights = TRUE, deriv = TRUE)
  e <- EL1(z, m + 0.01, return.weights = TRUE, deriv = TRUE)
  expect_equal(q[c("lam", "wts", "deriv")], e[c("lam", "wts", "deriv")], tolerance = 1e-3)

  # -logelr is convex in mu: for QEL on the whole line, for EL inside the hull, approximately [0.004, 4.49].
  conv.q <- diff(diff(-vapply(seq(-3, 8, 0.5), function(t) QEL(z, t)$logelr, numeric(1L))))
  conv.e <- diff(diff(-vapply(seq(0.1, 3, 0.1), function(t) EL1(z, t)$logelr, numeric(1L))))
  expect_true(all(c(conv.q, conv.e) > 0))

  # Far from the data, QEL grows like the fourth power of the distance and still meets the constraints,
  # up to the cancellation error of summing signed probabilities of order 1e5.
  s <- vapply(c(1e3, 2e3, 4e3), function(t) QEL(z, t)$logelr, numeric(1L))
  expect_equal(s[-1] / s[-3], c(16, 16), tolerance = 0.01)
  Z <- cbind(rchisq(15, 3), rexp(15))
  far <- QEL(Z, c(1e6, -1e6), return.weights = TRUE)
  expect_lt(max(abs(c(sum(far$wts), colSums(far$wts * Z)) - c(1, 1e6, -1e6)) / c(sum(abs(far$wts)), colSums(abs(far$wts * Z)))), 1e-10)
  # GEL solves in standardised units and reports the residual norm in the original ones.
  Z[, 2] <- 100 * Z[, 2]
  fit <- GEL(Z, mu = c(3, 90), type = "QEL")
  expect_equal(fit$logelr, QEL(Z, mu = c(3, 90))$logelr)
  expect_lt(fit$gradnorm, 1e-10)
})


test_that("QEL input validation and failure modes", {
  z <- c(-1, 1, 2, 3)
  errs <- list("length of ct" = quote(QEL(z, ct = 1)), "length of mu" = quote(QEL(z, mu = c(0, 0))),
               "Non-finite values of mu" = quote(QEL(z, mu = NA)), "Non-zero shift" = quote(QEL(z, shift = 0.1)),
               "length of lambda.init" = quote(QEL(z, lambda.init = c(0, 0))),
               "Non-finite starting lambdas" = quote(QEL(z, lambda.init = Inf)),
               "Non-finite centred observations" = quote(QEL(c(-1, NA))),
               "Invalid iteration limit" = quote(QEL(z, newton.control = list(itermax = 0))),
               "strictly positive weights" = quote(QEL(z, ct = c(-1, 2, 3, 4), weight.control = list(allow.negative = TRUE))))
  for (msg in names(errs)) expect_error(eval(errs[[msg]]), msg)

  # Collinear data: no solution off their line, no second derivative on it.
  set.seed(1)
  x <- rexp(30)
  off <- QEL(cbind(x, 2 * x), c(1, 3), shift = 0, deriv = TRUE)
  expect_equal(off[c("logelr", "exitcode", "deriv")], list(logelr = -Inf, exitcode = 3L, deriv = c(NA_real_, NA_real_)))
  expect_warning(utils::capture.output(on <- QEL(cbind(x, 2 * x), c(1, 2), deriv = TRUE, newton.control = list(verbose = TRUE))),
                 "second directional derivative")
  expect_true(on$exitcode == 0L && is.finite(on$deriv[1]) && is.na(on$deriv[2]))

  expect_equal(QEL(x, 2, newton.control = list(itermax = 1))[c("logelr", "exitcode")], list(logelr = -Inf, exitcode = 1L))
})

test_that("QEL keeps the relative accuracy of log-ELR near the weighted mean", {
  # Two points fix x = 1 -+ mu, so log-ELR = sum(y - y^2/2 + y^3/3 - y^4/4) = -mu^2 - mu^4/2. Dual terms
  # of order N left an absolute error of order eps N, a relative error of order eps / mu^2 = 2e-6.
  mu <- 1e-5
  # A value this small is compared absolutely by expect_equal; the ratio keeps the test relative.
  expect_equal(QEL(c(-1, 1), mu = mu)$logelr / (-mu^2 - mu^4 / 2), 1, tolerance = 1e-8)
})
