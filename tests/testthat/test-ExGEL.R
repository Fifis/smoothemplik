test_that("ExGEL1 continues the Taylor polynomial of every power", {
  z <- c(-2, -1, 0, 1, 3)
  ct <- c(2, 1, 3, 5, 2)
  taylor <- sapply(c(-0.5, 0, 0.4), function(gamma) {
    at <- CR(z, mu = -0.75, ct = ct, gamma = gamma, deriv = TRUE)  # The derivatives refer to the ray to the left
    at$logelr + 0.5 * at$deriv[1] + 0.5^2 / 2 * at$deriv[2]
  })
  value <- function(gamma, ...) {
    as.numeric(ExGEL1(z, -1.25, gamma, ct = ct, exgel.control = list(xlim = c(-0.75, 1.5)), ...))
  }
  expect_equal(c(value("HD"), value("ET"), value(0.4)), taylor)
  # The continuation uses the total of the processed counts and the transformed criterion.
  share <- function(fit, total) list(logelr = fit$logelr / total, deriv = fit$deriv / total)
  expect_equal(c(value(0.4, weight.control = list(renormalise = TRUE)), value(0.4, .score.transform = share)),
               rep(taylor[3] / 13, 2))
})

test_that("both methods place the automatic splice points by the same gap rule", {
  samples <- list(1:2, 1:3, c(1:3, 5), 1:5, 1:7, 1:10)
  limits <- list(c(1.05, 1.95), c(1.1, 2.9), c(1.15, 4.85), c(1.1, 4.9), c(1.5, 6.5), c(2, 9))
  xlim <- function(method, ...) attr(method(...), "xlim")
  expect_equal(c(lapply(samples, xlim, method = ExGEL1, mu = 0), lapply(samples, xlim, method = ExGEL2, mu = 0)),
               c(limits, limits))
  # If the weighted mean is even closer to the end of the sample, the splice is halfway between them.
  ct <- c(100, 1, 1, 1, 1)
  halfway <- (1 + weighted.mean(1:5, ct)) / 2
  expect_equal(c(xlim(ExGEL1, 1:5, 0, ct = ct)[1], xlim(ExGEL1, 5:1, 9, ct = ct)[2],
                 xlim(ExGEL2, 1:5, 0, ct = ct)[1], xlim(ExGEL2, 5:1, 9, ct = ct)[2]), rep(c(halfway, 6 - halfway), 2))
})

test_that("splice points without two derivatives are moved towards the weighted mean", {
  z <- c(-2, -1, 0, 1, 3)
  mu <- c(-9, 0, 9)
  flat <- function(fit, total) list(logelr = fit$logelr, deriv = if (fit$logelr < -1.5) c(NA, NA) else fit$deriv)
  # ET has a finite score at the hull, below the requested level.
  fits <- list(ExGEL1(z, mu, "ET", exgel.control = list(fmax = 1000)),
               ExGEL2(z, mu, "ET", exgel.control = list(fmax = 1000)),
               ExGEL1(z, mu, "ET", .score.transform = flat), ExGEL2(z, mu, "ET", .score.transform = flat))
  scores <- sapply(fits, as.numeric)
  xlim <- sapply(fits, attr, "xlim")
  expect_true(all(is.finite(scores), scores[1, ] < scores[2, ], scores[3, ] < scores[2, ], xlim > -2, xlim < 3))
  expect_error(ExGEL1(z, -9, "ET", .score.transform = flat, exgel.control = list(xlim = c(-1.9, 1))), "left splice")
})

test_that("the search for a splice handles rounded criteria and reports hopeless rays", {
  # The statistic r^2 increases in steps, and the level lies between two of them.
  # A strict search must not end below the level.
  ray <- function(radius, deriv = FALSE, step = 1e-9) {
    list(logelr = -step * ceiling(radius^2 / step) / 2, deriv = c(-radius, -1))
  }
  cut <- function(level, step) {
    exgelRayCut(function(...) ray(..., step = step), upper = 10, level = level, strict = TRUE)
  }
  levels <- 4 + c(3e-10, 7e-10, 1e-14)
  cuts <- Map(cut, levels, c(1e-9, 1e-9, 1e-13))
  expect_true(all(sapply(cuts, function(cut) -2 * cut$fit$logelr) >= levels,
                  abs(sapply(cuts, "[[", "radius") - 2) < 1e-8))
  flat <- function(radius, deriv = FALSE) list(logelr = -radius^2 / 2, deriv = c(NA, NA))
  expect_error(exgelRayCut(flat, upper = 10, level = 4), "two finite derivatives")
})

test_that("EL is exact up to the cut-off level, which must be verified if a target lies beyond it", {
  both <- function(...) c(ExGEL1(...), ExGEL2(...))
  z <- c(-1, -1, 2)
  mu <- c(-0.5, 1.3, 1.99)
  exact <- sapply(mu, function(m) EL0(z, m)$logelr)
  # The level is that of the second target, and only the third one is continued.
  control <- list(fmax = -2 * exact[2])
  cut <- both(z, mu, exgel.control = control)
  expect_equal(c(cut[-c(3, 6)], attr(ExGEL2(z, mu, exgel.control = control), "xlim")[2]),
               c(exact[1:2], exact[1:2], 1.3))
  expect_equal(both(5 + 256 * z, 5 + 256 * mu, exgel.control = control), cut)

  # EL attains this level closer to the hull than the solver can verify.
  high <- list(fmax = 1e6)
  square <- as.matrix(expand.grid(c(-1, 1), c(-1, 1)))
  expect_equal(c(both(z, mu, exgel.control = high), both(square, c(0.6, 0.1), exgel.control = high)),
               c(exact, exact, rep(EL1(square, c(0.6, 0.1))$logelr, 2)))
  expect_error(ExGEL1(-1:8, 0.1, ct = c(1e-8, rep(1, 9)), weight.control = list(tolerance = 0),
                      exgel.control = list(fmax = 60)), "requested EL cut-off")
})

test_that("vector targets are continued along the ray from the weighted mean", {
  # On its horizontal axis, a symmetric diamond is equivalent to its first coordinate.
  diamond <- rbind(c(6, -3), c(5, -2), c(4, -3), c(5, -4))
  mu <- 5 + c(0, 0.3, 0.999999, 1.000001, 5)
  score <- function(method, ...) {
    method(rbind(diamond, NA), cbind(mu, -3), "ET", ct = c(1, 1, 1, 1, 0), exgel.control = list(p = 0.9, df = 3), ...)
  }
  control <- list(fmax = qchisq(0.9, 3))
  expect_equal(c(score(ExGEL1), score(ExGEL2)), c(ExGEL1(diamond[, 1], mu, "ET", exgel.control = control),
                                                  ExGEL2(diamond[, 1], mu, "ET", exgel.control = control)))
  steep <- function(fit, total) list(logelr = fit$logelr, deriv = c(-1e200, -1))
  expect_equal(attr(suppressWarnings(score(ExGEL2, .score.transform = steep)), "taylor.fallback"),
               c(FALSE, FALSE, TRUE, TRUE, TRUE))

  # Collinear moments are continued in their span as in one dimension. Large values and long sums of equal
  # observations add rounding errors.
  x <- rep(c(-2, -1, 0.5, 1, 3, 4), each = 100)
  z <- cbind(x, -x / 3, 1e4 - x / 3)
  target <- c(6, -2, 1e4 - 2)
  control <- list(fmax = qchisq(0.999, 1))
  expect_equal(c(ExGEL1(z, target, lambda.init = rep(0, 3)), ExGEL2(z, target, exgel.control = list(p = NA, df = NA))),
               c(ExGEL1(x, 6, exgel.control = control), ExGEL2(x, 6, exgel.control = control)))
})

test_that("both splices reach a remote target through a thin cloud of moments", {
  # Moments (1, x)*(r - a) with a binary x: at a remote intercept a, their condition number is of the order of a.
  # Beyond its bridge, ExGEL2 is the Wald statistic n*(1/Q - 1), where Q is the mean of s2/(s2 + (m - a)^2)
  # over the two cells with means m and variances s2. Both statistics grow as a^2.
  set.seed(1)
  x <- rep(0:1, each = 10)
  r <- rnorm(20)
  m <- tapply(r, x, mean)
  s2 <- tapply(r, x, function(v) mean((v - mean(v))^2))
  stat <- function(f, a) as.numeric(-2 * f(cbind(1, x) * (r - a), mu = c(0, 0)))
  wald <- function(a) 20 * (1 / mean(s2 / (s2 + (m - a)^2)) - 1)
  expect_equal(sapply(c(1e2, 1e6, 1e10), function(a) stat(ExGEL2, a) / wald(a)), c(1, 1, 1), tolerance = 1e-5)
  expect_equal(stat(ExGEL1, 1e10) / 1e20, stat(ExGEL1, 1e6) / 1e12, tolerance = 1e-5)
})

test_that("the extrapolators pass on the settings of their estimators and validate their arguments", {
  x <- c(-2, -1, 0.5, 1, 3, 4)
  # The settings of single observations are dropped with their counts. Quartic EL is defined beyond the hull.
  shifted <- function(z, i, ...) {
    as.numeric(ExGEL1(z, 5, shift = i / 100, log.control = list(order = 2, lower = i / 100), verbose = TRUE,
                      newton.control = list(verbose = FALSE), ...))
  }
  expect_equal(c(shifted(c(x, NA), 1:7, ct = c(1, 1, 1, 1, 1, 1, 0)),
                 ExGEL1(-2:2, 2.3, .quartic = TRUE, exgel.control = list(fmax = 1000))),
               c(shifted(x, 1:6), QEL(-2:2, 2.3)$logelr))
  expect_error(ExGEL2(cbind(x, 2 * x), 0:1), "affine span")
})
