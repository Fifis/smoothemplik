test_that("weighted HD agrees with the analytical two-observation fit", {
  z <- c(-1, 1)
  mu <- 0.25
  ct <- c(3, 1)
  N <- sum(ct)
  w <- ct / N

  # With two support points the constraints determine the probabilities and their derivatives.
  p <- c(1 - mu, 1 + mu) / 2
  dp <- c(-0.5, 0.5)
  affinity <- sum(sqrt(w * p))
  lam <- (sqrt(w[1] / p[1]) - sqrt(w[2] / p[2])) / affinity
  deriv <- c(2 * N * sum(sqrt(w / p) * dp), -N * sum(sqrt(w) * dp^2 / p^(3 / 2)))
  fit <- HD(z, mu = mu, ct = ct, return.weights = TRUE, deriv = TRUE)

  expect_equal(fit[c("exitcode", "lam", "wts", "logelr", "deriv")],
               list(exitcode = 0L, lam = lam, wts = p, logelr = 4 * N * (affinity - 1), deriv = deriv),
               tolerance = 1e-10)
  expect_lt(fit$gradnorm, 1e-10)

  # A warm start outside the reciprocal domain must fall back to a feasible point.
  fallback <- HD(z, mu, ct, lambda.init = 20)
  expect_equal(fallback[c("exitcode", "lam", "logelr")], fit[c("exitcode", "lam", "logelr")])

  # Close to a hull endpoint, a nearly stationary objective still needs to meet the moment tolerance.
  near.face <- HD(z, mu = 0.975, ct = c(50, 1), return.weights = TRUE)
  expect_identical(near.face$exitcode, 0L)
  expect_equal(near.face$wts, c(0.0125, 0.9875), tolerance = 1e-10)

  # At the weighted mean the base measure is already feasible, and the radial direction is zero.
  centred <- HD(z, mu = sum(w * z), ct = ct, return.weights = TRUE, deriv = TRUE)
  expect_equal(centred[c("exitcode", "lam", "wts", "logelr", "deriv")],
               list(exitcode = 0L, lam = 0, wts = w, logelr = 0, deriv = c(0, 0)))
})


test_that("HD and CR distinguish a zero ray from a nearby target", {
  z <- c(-3, 2)
  ct <- c(2, 3)
  # The exact weighted mean is zero, but scaling the moments before the dot product
  # can produce a non-zero residual. A small, genuine shift must still have curvature.
  mu <- sum(ct * z) / sum(ct)
  nearby <- mu + 2^-42 * max(abs(z))
  curvature <- -sum(ct) / weighted.mean((z - mu)^2, ct)
  for (gamma in c(-0.5, 0.6)) {
    expect_identical(CR(z, mu, ct, gamma = gamma, deriv = TRUE)$deriv, c(0, 0))
    expect_equal(CR(z, nearby, ct, gamma = gamma, deriv = TRUE)$deriv[2L], curvature, tolerance = 1e-10)
  }
})


test_that("multivariate HD recovers the primal projection and its directional derivatives", {
  z <- rbind(c(-1, -1), c(1, -1), c(-1, 1), c(1, 1), c(10, -10))
  rownames(z) <- letters[1:5]
  ct <- c(6, 2, 3, 1, 0)
  mu <- c(0.15, -0.10)
  N <- sum(ct)
  w <- ct[1:4] / N

  # Parameterise the primal constraints on the four corners by the mass of the upper-right corner.
  a <- (1 + mu[1]) / 2
  b <- (1 + mu[2]) / 2
  primal.p <- function(t) c(1 - a - b + t, a - t, b - t, t)
  affinity.deriv <- function(t) sum(c(1, -1, -1, 1) * sqrt(w / primal.p(t))) / 2
  interval <- c(max(0, a + b - 1) + 1e-10, min(a, b) - 1e-10)
  p <- primal.p(uniroot(affinity.deriv, interval, tol = 1e-14)$root)
  fit <- HD(as.data.frame(z), mu, ct, return.weights = TRUE, deriv = TRUE)

  expect_identical(fit$exitcode, 0L)
  expect_equal(fit$wts, setNames(c(p, 0), rownames(z)), tolerance = 1e-10)
  expect_equal(drop(crossprod(fit$wts, z)), mu, tolerance = 1e-10)
  expect_equal(fit$logelr, -2 * N * sum((sqrt(p) - sqrt(w))^2), tolerance = 1e-10)

  # Recompute the outer score along the same fixed ray used to report the derivatives.
  ray <- mu - drop(crossprod(ct / N, z))
  ray <- ray / sqrt(sum(ray^2))
  step <- 2e-4
  edge.scores <- vapply(c(-step, step), function(h) HD(z, mu + h * ray, ct)$logelr, numeric(1L))
  finite.diff <- c(diff(edge.scores) / (2 * step), (sum(edge.scores) - 2 * fit$logelr) / step^2)
  expect_equal(fit$deriv, finite.diff, tolerance = 1e-6)

  scaled <- HD(z, mu, ct, return.weights = TRUE, deriv = TRUE, weight.control = list(renormalise = TRUE))
  expect_identical(scaled$exitcode, 0L)
  expect_equal(scaled[c("lam", "wts")], fit[c("lam", "wts")], tolerance = 1e-10)
  expect_equal(c(scaled$logelr, scaled$deriv), c(fit$logelr, fit$deriv) / N, tolerance = 1e-10)

  # Changing coordinate units preserves the projection and rescales the multiplier.
  units <- c(1e4, 1e-4)
  rescaled <- HD(sweep(z, 2, units, "*"), mu * units, ct, return.weights = TRUE)
  expect_identical(rescaled$exitcode, 0L)
  expect_equal(rescaled$lam * units, fit$lam, tolerance = 1e-10)
  expect_equal(rescaled[c("wts", "logelr")], fit[c("wts", "logelr")], tolerance = 1e-10)
})


test_that("HD does not accept a target outside the retained convex hull", {
  # This target is inside the coordinate box, but all convex combinations satisfy x + y <= 2.
  z <- rbind(c(0, 0), c(2, 0), c(0, 2), c(2, 2))
  fit <- HD(z, mu = c(1.25, 1.25), ct = c(2, 1, 1, 0), deriv = TRUE)
  expect_gt(fit$exitcode, 0L)
  expect_identical(fit$logelr, -Inf)
  expect_equal(fit$deriv, rep(NA_real_, 2L))
  expect_error(HD(c(-1, 1), ct = c(-1, 2)), "Negative weights")
  expect_error(HD(1:3, mu = 1:2), "length of mu")
  expect_error(HD(1:3, lambda.init = 1:2), "length of lambda.init")
})


test_that("HD requires an interior target relative to the retained moment space", {
  z <- rbind(c(0, 0), c(2, 0), c(0, 2))
  ct <- c(2, 1, 1)

  # Both a coordinate face and the oblique face require some implied mass to be zero.
  for (target in list(c(0, 0.5), c(1, 1))) {
    fit <- HD(z, mu = target, ct = ct)
    expect_gt(fit$exitcode, 0L)
    expect_identical(fit$logelr, -Inf)
  }

  expect_warning(HD(z, mu = c(0, 0.5), newton.control = list(verbose = TRUE)), "on a boundary")

  # A constant coordinate is redundant and leaves the feasible probabilities unchanged.
  expect_warning(capture.output(HD(cbind(z, 7), mu = c(0.6, 0.5, 7), ct = ct, deriv = TRUE, newton.control = list(verbose = TRUE))),
                 "second directional derivative")
  fit <- HD(cbind(z, 7), mu = c(0.6, 0.5, 7), ct = ct, return.weights = TRUE)
  expect_identical(fit$exitcode, 0L)
  expect_equal(fit$wts, c(0.45, 0.30, 0.25), tolerance = 1e-10)
})

