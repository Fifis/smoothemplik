test_that("GEL preconditions mixed units and returns multipliers and derivatives in data units", {
  set.seed(602)
  x <- cbind(runif(100), runif(100) * 2)
  ct <- sample(1:4, nrow(x), replace = TRUE)
  units <- c(1, 1e5)
  mu <- colMeans(x) + c(0.06, -0.03)
  z <- sweep(x, 2L, units, "*")
  target <- mu * units
  ray <- target - drop(crossprod(ct / sum(ct), z))
  ray <- ray / sqrt(sum(ray^2))

  for (type in c("EL", "ET")) {
    reference <- GEL(x, mu = mu, ct = ct, type = type, return.weights = TRUE, scale = FALSE)
    fit <- GEL(z, mu = target, ct = ct, type = type, return.weights = TRUE, deriv = TRUE)
    expect_equal(list(fit$exitcode, fit$logelr, fit$wts, fit$lam * units),
                 list(0L, reference$logelr, reference$wts, reference$lam), tolerance = 1e-9)

    # Differentiate the well-conditioned reference along the original unit ray.
    h <- 20
    scores <- vapply(c(-h, h), function(t) GEL(x, mu = mu + t * ray / units, ct = ct, type = type, scale = FALSE)$logelr, 0.0)
    expected <- c(diff(scores) / (2 * h), (sum(scores) - 2 * reference$logelr) / h^2)
    expect_equal(fit$deriv / expected, c(1, 1), tolerance = 1e-5)
  }

  # With one iteration available, the data-unit warm start must reach the solver intact.
  et <- ET(x, mu = mu, ct = ct)
  warm <- GEL(z, mu = target, ct = ct, type = "ET", lambda.init = et$lam / units, newton.control = list(itermax = 1L))
  expect_equal(list(warm$exitcode, warm$logelr), list(0L, et$logelr), tolerance = 1e-9)

  # Stop early enough to distinguish the scaled and data-unit residual norms.
  loose <- GEL(z, mu = target, ct = ct, type = "ET", newton.control = list(gradtol = 1), return.weights = TRUE)
  residual <- crossprod(sweep(z, 2L, target, "-"), loose$wts)
  expect_equal(loose$gradnorm, norm(residual, "F"), tolerance = 1e-9)
  expect_null(GEL(z, mu = target, ct = ct, type = "ET", newton.control = list(gradtol = 1))$wts)
})

test_that("GEL restores the scalar multiplier bracket and chooses scales from the original observations", {
  x <- c(-2, -1, 0, 1, 3)
  units <- 1e5
  reference <- GEL(x, mu = 0.25, deriv = TRUE, scale = FALSE)
  fit <- GEL(x * units, mu = 0.25 * units, deriv = TRUE)
  expect_equal(c(fit$lam, fit$bracket) * units, c(reference$lam, reference$bracket), tolerance = 1e-10)
  expect_equal(fit$deriv * c(units, units^2), reference$deriv, tolerance = 1e-10)

  # The original columns use the 95th percentile, the smallest positive
  # magnitude, and unit scale, respectively. The pseudo-point would alter the first two.
  moments <- cbind(seq_len(100L), c(rep(0, 98L), 3, 10), 0)
  scaled <- sweep(moments, 2L, c(95.05, 3, 1), "/")
  manual <- GEL(scaled, type = "ET", chull.fail = "adjusted", scale = FALSE, newton.control = list(itermax = 1L, gradtol = 0))

  # After one Newton step, the gradient tolerance just below or above the
  # manually scaled norm should determine whether the fit has converged.
  exitcodes <- vapply(c(0.999, 1.001) * manual$gradnorm, function(tol) {
    GEL(moments, type = "ET", chull.fail = "adjusted", newton.control = list(itermax = 1L, gradtol = tol))$exitcode
  }, integer(1L))
  expect_identical(exitcodes, c(1L, 0L))
})

test_that("GEL keeps adjusted pseudo-points in their original coordinates", {
  z <- cbind(1:5, 1e3 * c(4, 7, 3, 9, 1))
  ct <- c(1, 2, 1, 3, 4)
  for (mode in c("adjusted", "adjusted2", "balanced")) {
    reference <- GEL(z, ct = ct, type = "HD", chull.fail = mode, scale = FALSE)
    fit <- GEL(z, ct = ct, type = "HD", chull.fail = mode)
    expect_identical(lapply(c("point1", "point2"), function(name) attr(fit, name)),
                     lapply(c("point1", "point2"), function(name) attr(reference, name)))
    expect_equal(fit$logelr, reference$logelr, tolerance = 1e-9)
  }
})

test_that("Scaled Euclidean fits retain the variance-weight support", {
  x <- as.matrix(expand.grid(x = c(-1, 0, 1), y = c(-1, 1)))
  mu <- c(0.25, -0.15)
  ct <- c(2, 1, 0, 4, 3, 9)
  vt <- c(1, 2, 3, 1, 2, 0)
  units <- c(1e8, 1)
  z <- sweep(x, 2L, units, "*")
  reference <- EuL(x, mu = mu, ct = ct, vt = vt, return.weights = TRUE)
  fit <- GEL(z, mu = mu * units, ct = ct, vt = vt, type = "EuL", return.weights = TRUE)
  special <- GEL(z, mu = mu * units, ct = ct, vt = vt, type = "CR", gamma = 1, return.weights = TRUE)

  expect_equal(list(fit$exitcode, fit$logelr, fit$wts, fit$lam * units),
               list(0L, reference$logelr, reference$wts, reference$lam), tolerance = 1e-9)
  expect_equal(fit[c("logelr", "wts", "lam", "f.root")], special[c("logelr", "wts", "lam", "f.root")])
  expect_true(fit$wts[3L] != 0 && fit$wts[6L] == 0)
})

test_that("SGEL forwards the outer scaling switch to each local fit", {
  z <- as.matrix(expand.grid(x = c(0, 0.5, 1), y = c(-1, 0, 1) * 1e5))
  theta <- c(0.65, 2e4)
  rho <- function(theta, data) sweep(data, 2L, theta, "-")
  weights <- matrix(1 / nrow(z), nrow(z), nrow(z))
  control <- list(renormalise = TRUE, tolerance = 0, truncate.to = 0)
  for (scale in c(TRUE, FALSE)) {
    row <- GEL(rho(theta, z), ct = weights[1L, ], type = "ET", weight.control = control, scale = scale)
    sel <- SGEL(rho, theta, z, sel.weights = weights, type = "ET", scale = scale, attach.attributes = c("ELRs", "lam"))
    expect_equal(attr(sel, "ELRs"), rep(row$logelr, nrow(z)))
    expect_equal(attr(sel, "lam"), rep(row$lam, nrow(z)))
  }
})
