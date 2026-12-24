test_that("a binding cap gives the analytical probabilities and estimator-specific score", {
  # With the first mass fixed at its cap, calibration determines the other two.
  z <- matrix(c(0, 9, 1, 2), dimnames = list(c("a", "dropped", "b", "c"), NULL))
  ct <- c(0.03, 0, 0.47, 0.5)
  p <- setNames(c(0.015, 0, 0.51, 0.475), rownames(z))
  keep <- ct > 0
  q <- ct[keep]
  r <- p[keep] / q
  y <- r - 1
  vt <- c(0.2, 0.3, 0.1, 0.4)
  gamma <- 0.35
  loss <- c(EL0 = -sum(q * log(r)), HD = 2 * sum(q * (sqrt(r) - 1)^2), ET = sum(p[keep] * log(r)),
            EuL = sum((p - ct)^2 / (2 * vt)), QEL = sum(q * (y^2 / 2 - y^3 / 3 + y^4 / 4)),
            CR = sum(q * (r^(gamma + 1) - 1 - (gamma + 1) * y) / (gamma * (gamma + 1))))
  args <- list(z = z, ct = ct, mu = 1.46, upper = c(0.5, 0, Inf, Inf), lower = c(0, 0, 0, 0.9), return.weights = TRUE)
  options <- list(EL0 = list(deriv = TRUE), EuL = list(vt = vt), CR = list(gamma = gamma))
  for (type in names(loss)) {
    # Automatic EL uses EL0 here. Its derivatives refer to the scalar target.
    solver <- if (type == "EL0") "EL" else type
    fit <- do.call(GEL, c(args, list(type = solver), options[[type]]))
    expected <- list(exitcode = 0L, wts = p, logelr = -loss[[type]])
    if (type == "EL0") {
      dp <- c(0, -1, 1)
      expected$deriv <- c(sum(dp / r), -sum((dp / r)^2 / q))
    }
    expect_equal(fit[names(expected)], expected, tolerance = 1e-9, info = type)
  }
})

test_that("a bounded finite-loss fit can assign zero mass on a coordinate face", {
  z <- rbind(c(0, 0), c(0, 2), c(1, 1))
  fit <- GEL(z, mu = c(0, 1), type = "HD", upper = 2, return.weights = TRUE)
  expect_equal(fit[c("exitcode", "wts")], list(exitcode = 0L, wts = c(0.5, 0.5, 0)))
})

test_that("ratio bounds can exclude a target inside the ordinary hull", {
  fit <- GEL(0:2, mu = 0.6, ct = c(0.03, 0.47, 0.5), type = "CR", gamma = 0.35, lower = c(0, 0, 0.9))
  expect_equal(fit[c("exitcode", "logelr")], list(exitcode = 6L, logelr = -Inf))
})

test_that("vacuous bounds preserve the signed quartic fit", {
  fit <- QEL(0:1, mu = 2, lower = 0, upper = Inf, return.weights = TRUE)
  expect_equal(fit[c("exitcode", "wts")], list(exitcode = 0L, wts = c(-1, 2)), tolerance = 1e-9)
})

test_that("bounded calibration rejects invalid limits, counts, and adjustments", {
  expect_error(GEL(0:2, type = "ET", upper = NA_real_), "Ratio bounds must satisfy")
  expect_error(EuL(0:2, ct = c(-1, 2, 1), upper = 2), "requires finite positive counts")
  expect_error(GEL(0:2, type = "ET", upper = 2, chull.fail = "adjusted"), "require chull.fail = 'none'")
})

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

  # At the weighted mean the ray has zero length, and the slope in data units is still zero.
  expect_equal(GEL(z, mu = drop(crossprod(ct / sum(ct), z)), ct = ct, deriv = TRUE)$deriv[1], 0, tolerance = 1e-12)
})

test_that("GEL restores the scalar multiplier bracket, and the solver applies gradtol in power-of-two quantile units", {
  x <- c(-2, -1, 0, 1, 3)
  units <- 1e5
  reference <- GEL(x, mu = 0.25, deriv = TRUE, scale = FALSE)
  fit <- GEL(x * units, mu = 0.25 * units, deriv = TRUE)
  expect_equal(c(fit$lam, fit$bracket) * units, c(reference$lam, reference$bracket), tolerance = 1e-10)
  expect_equal(fit$deriv * c(units, units^2), reference$deriv, tolerance = 1e-10)

  # Each column is divided by the power of two in (q/2, q], q being the 90th percentile of its non-zero
  # magnitudes, here including the pseudo-point near (-116, -0.3, 0): 91 among 101 values gives 64,
  # 3 among {0.3, 3, 10} gives 2, and the zero column keeps 1.
  moments <- cbind(seq_len(100L), c(rep(0, 98L), 3, 10), 0)
  one.step <- GEL(moments, type = "ET", chull.fail = "adjusted", return.weights = TRUE,
                  newton.control = list(itermax = 1L, gradtol = 0))
  residual <- crossprod(rbind(moments, attr(one.step, "point1")), one.step$wts)
  expect_equal(one.step$gradnorm, norm(residual, "F"), tolerance = 1e-9)

  # After one Newton step, the gradient tolerance just below or above the
  # norm in the solver's units should determine whether the fit has converged.
  exitcodes <- vapply(c(0.999, 1.001) * norm(residual / c(64, 2, 1), "F"), function(tol) {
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

test_that("force turns the error of a failed fit into a warning and returns the last iterate", {
  # The squares of the third row overflow, so the first Newton step cannot be computed.
  z <- cbind(c(-2, -1, 3e200, 1, 2), c(1, 3, -2e200, -3, 1))
  failure <- tryCatch(GEL(z, type = "ET", upper = 4), error = conditionMessage)
  expect_warning(fit <- GEL(z, type = "ET", upper = 4, force = TRUE),
                 "GEL failed (exit code 4): Could not compute the Newton step, because the Hessian is not finite", fixed = TRUE)
  expect_equal(c(failure, fit[c("exitcode", "logelr", "lam")]),
               list(paste("GEL failed (exit code 4):", fit$message), exitcode = 4L, logelr = 0, lam = c(0, 0)))

  # The gradient norm of an unfinished fit is in the original units.
  z <- cbind(c(-2, -1, 3, 1, 2), 1000 * c(1, 3, -2, -3, 1))
  mu <- c(0.4, 300)
  last <- suppressWarnings(GEL(z, mu = mu, type = "EL1", newton.control = list(itermax = 1L), return.weights = TRUE, force = TRUE))
  expect_equal(last$gradnorm, 5 * norm(crossprod(sweep(z, 2L, mu), last$wts), "F"))
  # The derivatives of the profile assume the optimal multiplier, which an unfinished shifted fit does not have.
  shifted <- suppressWarnings(GEL(-2:2, mu = 0.8, type = "EL1", shift = 0.03, newton.control = list(itermax = 1L), deriv = TRUE, force = TRUE))
  expect_identical(shifted$deriv, c(NA_real_, NA_real_))
})
