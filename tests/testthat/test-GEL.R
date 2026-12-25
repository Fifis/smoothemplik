test_that("a binding cap gives the analytical probabilities and the score of every estimator", {
  # With the first mass at its cap, the total mass and the moment determine the other two.
  z <- cbind(c(a = 0, dropped = 9, b = 1, c = 2))
  ct <- c(0.03, 0, 0.47, 0.5)
  vt <- c(0.2, 0.3, 0.1, 0.4)
  p <- c(a = 0.015, dropped = 0, b = 0.51, c = 0.475)
  y <- (p / ct - 1)[-2]
  capped <- function(type, ...) {
    GEL(z, ct, mu = 1.46, type = type, lower = c(0, 0, 0, 0.9), upper = c(0.5, 0, Inf, Inf), return.weights = TRUE,
        ...)[c("exitcode", "wts", "logelr")]
  }
  scores <- c(sum(ct * log(p / ct), na.rm = TRUE), -2 * sum((sqrt(p) - sqrt(ct))^2),
              -sum(p * log(p / ct), na.rm = TRUE), -sum(p * ((p / ct)^0.35 - 1), na.rm = TRUE) / 0.35 / 1.35,
              -sum(ct[-2] * (y^2 / 2 - y^3 / 3 + y^4 / 4)), -sum((p - ct)^2 / vt) / 2)
  expect_equal(list(capped("EL"), capped("HD"), capped("ET"), capped("CR", gamma = 0.35), capped("QEL"),
                    capped("EuL", vt = vt)),
               lapply(scores, function(score) list(exitcode = 0L, wts = p, logelr = score)))

  # Bounds can exclude a target inside the hull, and rounding can hide the solution close to its end.
  # Bounded HD can put all the mass on a face.
  expect_equal(c(GEL(z, ct, mu = 0.6, type = "CR", gamma = 0.35, lower = c(0, 0, 0, 0.9))$exitcode,
                 GEL(-1:2, mu = 2 - 1e-7, type = "CR", gamma = -8, upper = 4)$exitcode), c(6, 3))
  expect_equal(GEL(rbind(c(0, 0), c(0, 2), c(1, 1)), mu = c(0, 1), type = "HD", upper = 2, return.weights = TRUE)$wts,
               c(0.5, 0.5, 0))
  # Vacuous bounds keep the negative weights of QEL.
  # Near the pole of a large power, the bounded fit needs a final calibration.
  expect_equal(GEL(0:1, mu = 2, type = "CR", quartic = TRUE, lower = 0, upper = Inf, return.weights = TRUE)$wts,
               c(-1, 2))
  expect_equal(GEL(-1:2, mu = 1, type = "CR", gamma = 5, upper = 4)$logelr, CR(-1:2, 1, gamma = 5)$logelr)
  expect_error(GEL(0:2, type = "ET", upper = 2, chull.fail = "adjusted"), "Ratio bounds in GEL require chull.fail")
})

test_that("GEL gives the same fit in any units and returns its multipliers and diagnostics in the units of the data", {
  X <- cbind(c(-1.2, 0.4, 2.1, -0.3, 1.7, 0.9, -2, 0.1), c(0.5, 1.3, 0.2, 2.2, 0.8, 1.9, 0.4, 1.1))
  ct <- c(2, 1, 3, 0, 2, 4, 1, 3)
  mu <- c(0.3, 1)
  units <- c(1, 1e5)
  Z <- sweep(X, 2, units, "*")
  fields <- c("exitcode", "logelr", "wts")
  for (type in c("EL", "ET", "EuL")) {
    reference <- GEL(X, ct, mu, type = type, return.weights = TRUE, scale = FALSE)
    fit <- GEL(Z, ct, mu * units, type = type, return.weights = TRUE)
    expect_equal(c(fit[fields], list(fit$lam * units)), c(reference[fields], list(reference$lam)))
  }
  # From the right start, one iteration suffices.
  start <- ET(X, mu, ct)
  expect_equal(GEL(Z, ct, mu * units, type = "ET", lambda.init = start$lam / units,
                   newton.control = list(itermax = 1))$logelr, start$logelr)
  scalar <- function(units) {
    fit <- GEL(-2:3 * units, mu = 0.25 * units, deriv = TRUE)
    c(fit$lam * units, fit$bracket * units, fit$deriv * units^(1:2))
  }
  expect_equal(scalar(1e5), scalar(1))
})

test_that("gradtol applies in units of the power of two in (q / 2, q], where q is the 90% quantile of the moments", {
  # The 90% quantiles of the non-zero magnitudes are 91 and 3, and the zero column has no scale.
  # The pseudo-point is not counted.
  moments <- cbind(1:100, c(rep(0, 98), 3, 10), 0)
  one.step <- function(gradtol) {
    GEL(moments, type = "ET", chull.fail = "adjusted", return.weights = TRUE,
        newton.control = list(itermax = 1, gradtol = gradtol))
  }
  fit <- one.step(0)
  residual <- crossprod(rbind(moments, attr(fit, "point1")), fit$wts)
  expect_equal(fit$gradnorm, sqrt(sum(residual^2)))
  limit <- sqrt(sum((residual / c(64, 2, 1))^2))
  expect_equal(c(one.step(0.999 * limit)$exitcode, one.step(1.001 * limit)$exitcode), c(1, 0))
})

test_that("the continuations do not depend on the scaling, even with extreme moments and counts", {
  # The 90% quantile is just below 2^4, 5e-324 cannot be divided, and the
  # first count vanishes after the division by the total.
  value <- function(smallest, chull.fail, scale) {
    GEL(c(7, 20, 16 - 2^-49, 1, smallest, 2, 5), ct = c(5e-324, 1, 2, 1, 1, 3, 1), chull.fail = chull.fail,
        scale = scale, weight.control = list(renormalise = TRUE, tolerance = 0))$logelr
  }
  expect_equal(c(value(1, "taylor", TRUE), value(1, "extended", TRUE), value(5e-324, "taylor", TRUE)),
               c(value(1, "taylor", FALSE), value(1, "extended", FALSE), value(5e-324, "taylor", FALSE)))
  expect_error(GEL(c(-1.7e308, 1, 1.7e308), mu = 1.7e308, chull.fail = "taylor"), "Non-finite centred observations")
})

test_that("force turns the error of a failed fit into a warning and returns the last iterate", {
  # The squares of the third row overflow, so the first Newton step cannot be computed.
  z <- cbind(c(-2, -1, 3e200, 1, 2), c(1, 3, -2e200, -3, 1))
  reason <- "GEL failed (exit code 4): Could not compute the Newton step, because the Hessian is not finite"
  expect_error(GEL(z, type = "ET", upper = 4), reason, fixed = TRUE)
  expect_warning(fit <- GEL(z, type = "ET", upper = 4, force = TRUE), reason, fixed = TRUE)
  expect_equal(fit[c("exitcode", "logelr", "lam")], list(exitcode = 4L, logelr = 0, lam = c(0, 0)))

  # An unfinished fit reports its gradient in the original units, and no
  # derivatives, which assume the optimal multiplier.
  z <- cbind(c(-2, -1, 3, 1, 2), 1000 * c(1, 3, -2, -3, 1))
  mu <- c(0.4, 300)
  last <- suppressWarnings(GEL(z, mu = mu, type = "EL1", shift = 0.03, newton.control = list(itermax = 1),
                               return.weights = TRUE, deriv = TRUE, force = TRUE))
  expect_equal(last[c("gradnorm", "deriv")],
               list(gradnorm = 5 * sqrt(sum(crossprod(sweep(z, 2, mu), last$wts)^2)), deriv = c(NA_real_, NA)))
  # If the similarity map fails, the forced fit is the untreated one.
  expect_warning(fit <- GEL(c(-1, 1), mu = 4, type = "HD", chull.fail = "extended", force = TRUE),
                 "Could not verify the inverse")
})
