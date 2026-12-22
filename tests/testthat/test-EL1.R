test_that("EL0 and EL1 agree with the analytical two-observation fit and its derivatives", {
  z <- c(-1, 1)
  ct <- c(3, 1)
  N <- sum(ct)
  mu <- 0.25
  p <- c(1 - mu, 1 + mu) / 2
  dp <- c(-0.5, 0.5)
  expected <- list(exitcode = 0L, wts = p, logelr = sum(ct * log(N * p / ct)),
                   deriv = c(sum(ct * dp / p), -sum(ct * dp^2 / p^2)))
  for (fit in list(EL0, EL1))
    expect_equal(fit(z, mu = mu, ct = ct, return.weights = TRUE, deriv = TRUE)[names(expected)], expected)

  # At the weighted mean the radial derivative vanishes in every dimension.
  X <- cbind(c(-1, 2, 0, 3, -2, 1), c(0, 1, -2, 1, 2, -1))
  expect_equal(EL1(X, mu = colMeans(X), deriv = TRUE)$deriv[1], 0, tolerance = 1e-12)

  # Unequal counts: the scalar solver works in the data coordinate, the vector solver along the ray.
  z <- c(1, 4, 5, 5, 6, 6)
  a <- EL0(z, mu = 1.2, ct = 1:6, deriv = TRUE, return.weights = TRUE)
  b <- EL1(z, mu = 1.2, ct = 1:6, deriv = TRUE, return.weights = TRUE)
  expect_equal(b[c("lam", "logelr", "wts")], a[c("lam", "logelr", "wts")], tolerance = 1e-10)
  expect_equal(b$deriv, a$deriv * c(-1, 1), tolerance = 1e-10)
})


test_that("a constant shift rescales the multiplier and the probabilities", {
  # 1 + s + lambda z = (1 + s)(1 + lambda0 z), so lambda = (1 + s) lambda0 and log-ELR falls by N log(1 + s).
  x <- c(-2, -1, 0.5, 1, 3)
  s <- 0.3
  for (fit in list(EL0, EL1)) {
    a <- fit(x, mu = 0.2, return.weights = TRUE)
    b <- fit(x, mu = 0.2, shift = s, return.weights = TRUE)
    expect_equal(c(b$lam / a$lam, b$logelr - a$logelr, sum(b$wts)), c(1 + s, -length(x) * log(1 + s), 1 / (1 + s)))
    expect_identical(b$exitcode, 0L)  # The FOC implies sum(wts * (1 + s)) = 1, not sum(wts) = 1
  }
  expect_error(EL1(x, shift = 1:2), "finite numeric scalar")
})


test_that("Owen's pseudo-logarithm gives the same finite statistic in both solvers outside the hull", {
  z <- c(-3, 1, 2, 4)
  control <- list(order = 2, lower = 0.25, upper = 2)
  fits <- lapply(c(-4, 0.5, 5), function(m) {
    a <- EL0(z, mu = m, log.control = control)
    b <- EL1(z, mu = m, log.control = control)
    c(a$logelr, a$lam, b$logelr, b$lam)
  })
  expect_true(all(is.finite(unlist(fits))))
  expect_equal(lapply(fits, `[`, 1:2), lapply(fits, `[`, 3:4), tolerance = 1e-10)
  # Inside the thresholds the pseudo-logarithm is the logarithm.
  expect_equal(fits[[2]][1], EL0(z, mu = 0.5)$logelr)
  # With the default lower threshold 1/n, every EL probability satisfies 1 + lambda z >= 1/n, so
  # the pseudo-likelihood equals EL everywhere inside the hull (Owen, 2001, Section 3.14).
  expect_equal(vapply(c(-2.5, 0.5, 3.5), function(m) EL0(z, mu = m, log.control = list(order = 2))$logelr, 0),
               vapply(c(-2.5, 0.5, 3.5), function(m) EL0(z, mu = m)$logelr, 0))
})


test_that("EL1 validates its inputs and does not report unconverged fits", {
  x <- c(-2, -1, 0.5, 1, 3)
  expect_error(EL1(x, mu = 1:2), "length of mu")
  expect_error(EL1(x, mu = NA), "Non-finite values of mu")
  expect_error(EL1(x, lambda.init = 1:2), "length of lambda.init")
  expect_error(EL1(x, lambda.init = Inf), "Non-finite starting lambdas")
  expect_error(EL1(x, log.control = list(order = 4, lower = 1:2)), "length of lower")
  expect_error(EL1(x, log.control = list(order = 4, upper = 1:2)), "length of upper")
  expect_equal(EL1(x, mu = 0.2, newton.control = list(itermax = 1))[c("logelr", "exitcode")], list(logelr = -Inf, exitcode = 1L))
  expect_warning(far <- EL1(x, mu = 5, deriv = TRUE, newton.control = list(verbose = TRUE)), "coordinate bounds")
  expect_equal(far[c("logelr", "deriv", "exitcode")], list(logelr = -Inf, deriv = c(NA_real_, NA_real_), exitcode = 5L))
})

test_that("bounded EL agrees with analytical upper- and lower-bound fits", {
  z <- 0:2
  ct <- c(0.03, 0.47, 0.5)
  mu <- 0.76
  check <- function(fit, p, dp) {
    expect_identical(fit$exitcode, 0L)
    expect_equal(fit$wts, p, tolerance = 1e-10)
    expect_equal(fit$logelr, sum(ct * log(p / ct)), tolerance = 1e-10)
    radial.sign <- sign(mu - sum(ct * z) / sum(ct))
    expect_equal(fit$deriv, c(radial.sign * sum(ct * dp / p), -sum(ct * (dp / p)^2)), tolerance = 1e-9)
  }
  check(EL1(z, mu, ct, upper = c(10, Inf, Inf), return.weights = TRUE, deriv = TRUE),
        c(0.3, 0.64, 0.06), c(0, -1, 1))
  check(EL1(z, mu, ct, lower = c(0, 0, 0.5), return.weights = TRUE, deriv = TRUE),
        c(0.49, 0.26, 0.25), c(-1, 1, 0))

  ordinary <- EL1(z, mu, ct, return.weights = TRUE)
  expect_identical(EL1(z, mu, ct, lower = 0, upper = Inf, return.weights = TRUE), ordinary)
  expect_equal(EL1(z, mu, ct, upper = 100, return.weights = TRUE)$wts, ordinary$wts, tolerance = 1e-10)
})

test_that("bounded EL refines early stops and keeps row-specific bounds aligned", {
  z <- cbind(x = c(0, 77, 1, 2))
  rownames(z) <- letters[1:4]
  ct <- c(0.03, 0, 0.47, 0.5)
  upper <- c(10, 0, Inf, Inf)
  fit <- EL1(z, 0.76, ct, upper = upper, return.weights = TRUE, newton.control = list(ftol = 10))
  expect_identical(fit$exitcode, 0L)
  expect_gt(fit$iter, 1L)
  expect_equal(fit$wts, stats::setNames(c(0.3, 0, 0.64, 0.06), letters[1:4]), tolerance = 1e-10)
  expect_equal(EL(z, ct, 0.76, upper = upper, return.weights = TRUE)$wts, fit$wts, tolerance = 1e-10)
  expect_equal(GEL(z, ct, 0.76, upper = upper, return.weights = TRUE)$wts, fit$wts, tolerance = 1e-10)
  expect_error(EL1(z, 0.76, ct, lower = 1:2), "length one")
  expect_error(EL1(z, 0.76, ct, lower = 2, upper = 1), "lower <= upper")
  expect_error(EL1(z, 0.76, ct, shift = 0.1, upper = upper), "unshifted")
})

test_that("bounded EL distinguishes certified infeasibility from an iteration limit", {
  z <- 0:2
  ct <- c(0.03, 0.47, 0.5)
  upper <- c(10, Inf, Inf)
  impossible <- EL1(z, 0.74, ct, lower = 0.1, upper = upper, return.weights = TRUE)
  expect_equal(impossible[c("exitcode", "logelr", "wts")], list(exitcode = 6L, logelr = -Inf, wts = numeric(3)))
  expect_identical(EL1(z, 0.76, ct, upper = 0.99)$exitcode, 6L)
  expect_identical(EL1(z, 0.76, ct, upper = upper, newton.control = list(itermax = 1))$exitcode, 1L)

  # With these caps, x + y cannot attain 1.4 even though both 0.7 margins can.
  square <- rbind(c(0, 0), c(0, 1), c(1, 0), c(1, 1))
  expect_identical(EL1(square, c(0.7, 0.7), lower = 0.1, upper = c(Inf, Inf, Inf, 1.2))$exitcode, 6L)
})


test_that("each weight convention applies the appropriate square and diamond certificates", {
  square <- as.matrix(expand.grid(x = c(-1, 1), y = c(-1, 1)))
  diamond <- rbind(c(1, 0), c(0, 1), c(-1, 0), c(0, -1))
  methods <- list(EL = EL1, ET = ET, HD = HD, negative = function(...) CR(..., gamma = -0.75),
                  clipped = function(...) CR(..., gamma = 0.6))
  thin <- rbind(c(1, 1), c(0, 2^-40))
  cases <- list(vertex = list(square, c(1, 1)), edge = list(square, c(1, 0)), exterior = list(square, c(0, 2)),
                oblique.face = list(diamond, c(0.5, 0.5)), oblique.exterior = list(diamond, c(0.95, 0.95)),
                near.exterior = list(diamond, c(0.5 + 2^-49, 0.5)),
                thin.exterior = list(diamond %*% thin, drop(c(0.875, 0.875) %*% thin)))
  fits <- lapply(cases, function(args) {
    lapply(methods, function(method) method(args[[1L]], mu = args[[2L]], return.weights = TRUE, deriv = TRUE))
  })

  # Clipped fits can put probability one on a vertex or split it along a face.
  expected <- matrix(5L, length(methods), length(cases), dimnames = list(names(methods), names(cases)))
  expected["clipped", c("vertex", "edge", "oblique.face")] <- 0L
  codes <- vapply(fits, function(case) vapply(case, function(fit) fit$exitcode, 0L), expected[, 1L])
  expect_identical(codes, expected)
  unusable <- function(fit) identical(fit$logelr, -Inf) && identical(fit$deriv, rep(NA_real_, 2L)) && all(fit$wts == 0)
  failed <- vapply(fits, function(case) vapply(case, unusable, FALSE), expected[, 1L] == 5L)
  expect_identical(failed, expected == 5L)
  expect_equal(list(vertex = fits$vertex$clipped$wts, edge = fits$edge$clipped$wts, oblique = fits$oblique.face$clipped$wts),
               list(vertex = c(0, 0, 0, 1), edge = c(0, 0.5, 0, 0.5), oblique = c(0.5, 0.5, 0, 0)), tolerance = 1e-9)

  # Signed weights can balance the exterior target and still have unit mass.
  signed <- CR(square, mu = c(0, 2), gamma = 1, return.weights = TRUE)
  # A much farther target makes the unit mass unresolvable in the fitted signed weights.
  far <- CR(square, mu = c(0, 2^56), gamma = 1)
  expect_equal(list(signed = signed[c("exitcode", "logelr", "wts")], far = far[c("exitcode", "logelr")]),
               list(signed = list(exitcode = 0L, logelr = -8, wts = c(-0.25, -0.25, 0.75, 0.75)), far = list(exitcode = 3L, logelr = -Inf)))
})


test_that("geometry is certified on the eligible support independently of Newton's stopping code", {
  simplex <- rbind(0, diag(3))
  face <- c(3, 3, 2)/8
  diamond <- rbind(c(1, 0), c(0, 1), c(-1, 0), c(0, -1))
  oblique <- c(0.5, 0.5)
  fits <- list(simplex.el = EL1(simplex, face), simplex.et = ET(simplex, face), simplex.hd = HD(simplex, face),
               simplex.cr = CR(simplex, face, gamma = -0.75), exterior = EL1(simplex, face + c(0, 0, 2^-49)),
               dropped = EL1(rbind(diamond, c(2, 2)), oblique, ct = c(1, 1, 1, 1, 0)),
               small.counts = ET(diamond, oblique, ct = c(1, 1, 1e-14, 1e-14), weight.control = list(tolerance = 0)),
               one.iteration = EL1(diamond, oblique, newton.control = list(itermax = 1L)))
  expect_identical(unname(vapply(fits, function(fit) fit$exitcode, 0L)), rep(5L, length(fits)))

  square <- as.matrix(expand.grid(x = c(-1, 1), y = c(-1, 1)))
  controls <- list(list(itermax = 1L), list(itermax = 1L, gradtol = 10))
  status <- lapply(controls, function(control) {
    EL1(square, c(0.4, -0.3), deriv = TRUE, newton.control = control)[c("exitcode", "logelr", "deriv")]
  })
  expect_identical(status, lapply(c(1L, 3L), function(code) list(exitcode = code, logelr = -Inf, deriv = rep(NA_real_, 2L))))
})


test_that("the certificate preserves near-face and relative-interior fits", {
  diamond <- rbind(c(1, 0), c(0, 1), c(-1, 0), c(0, -1))
  gap <- 2^-20
  units <- c(2^-30, 2^30)
  z <- sweep(rbind(diamond, c(3, 5)), 2L, units, "*")
  mu <- (0.5 - gap) * units
  ct <- c(1, 1, 1, 1, 0)
  p <- c(rep((1 - gap)/2, 2L), rep(gap/2, 2L), 0)
  fit <- EL1(z, mu, ct = ct, return.weights = TRUE)
  residual <- drop(crossprod(fit$wts, sweep(z, 2L, mu, "-"))) / units
  score <- sum(log(4 * p[ct > 0]))
  expect_equal(list(code = fit$exitcode, p = fit$wts, positive = all(fit$wts[ct > 0] > 0), mass = sum(fit$wts),
                    residual = residual, score = c(fit$logelr, EL1(z, mu, ct = ct)$logelr)),
               list(code = 0L, p = p, positive = TRUE, mass = 1, residual = c(0, 0), score = rep(score, 2L)), tolerance = 1e-9)

  # Along the symmetric diagonal, the moments and symmetry determine these probabilities for every power.
  gap <- 2^-10
  target <- rep(0.5 - gap, 2L)
  methods <- list(ET, HD, function(...) CR(..., gamma = -0.75), function(...) CR(..., gamma = 0.6))
  fits <- lapply(methods, function(method) method(diamond, target, return.weights = TRUE)[c("exitcode", "wts")])
  expect_equal(fits, rep(list(list(exitcode = 0L, wts = rep(c((1 - gap)/2, gap/2), each = 2L))), length(fits)), tolerance = 1e-8)

  # A near-dependent change of coordinates leaves the EL probabilities unchanged.
  target <- c(1, 2)/8
  map <- rbind(c(1, 1), c(0, 2^-24))
  fields <- c("exitcode", "wts", "logelr")
  fit <- EL1(diamond %*% map, mu = drop(target %*% map), return.weights = TRUE)
  expect_equal(fit[fields], EL1(diamond, target, return.weights = TRUE)[fields], tolerance = 1e-8)

  line <- cbind(-2:2, 4 * (-2:2))
  fit.line <- EL1(line, mu = c(0.5, 2), return.weights = TRUE)
  expect_equal(list(on.line = fit.line[fields], off.line = EL1(line, mu = c(0.5, 2 + 2^-49))$exitcode),
               list(on.line = EL1(line[, 1L], mu = 0.5, return.weights = TRUE)[fields], off.line = 5L))
})

test_that("log-ELR keeps its relative accuracy near the weighted mean", {
  # Two points fix the weights at (1 -+ mu)/2, so log-ELR = log(1 - mu^2) for every variant whose logarithm
  # is exact there. Rounding 1 + lambda'z would leave a relative error of order eps / mu^2 = 2e-6; log1p
  # keeps it near eps / mu = 2e-11.
  mu <- 1e-5
  exact <- log1p(-mu^2)
  fits <- c(EL1 = EL1(c(-1, 1), mu = mu)$logelr, EL0 = EL0(c(-1, 1), mu = mu)$logelr,
            Taylor = EL1(c(-1, 1), mu = mu, log.control = list(order = 4))$logelr)
  # A value this small is compared absolutely by expect_equal; the ratio keeps the test relative.
  expect_equal(fits / exact, c(EL1 = 1, EL0 = 1, Taylor = 1), tolerance = 1e-8)
})

test_that("the Taylor-extended fit reproduces EL when every tilt stays on the exact branch", {
  # Rounding noise in log(1 + s) once stopped Newton early here, with a relative error of 3e-8 in lambda.
  z <- c(0.5, -1.6, -1.5, -0.1, 0.5, -0.5, 0.1, -0.8, -1.1, -1, -1.4, 0.1, 1.4, -1.3, 1.5, 0.7, -1.1, 0.6, -1,
         2.2, -0.2, -0.5, 0.4, -0.6, -0.8, 0.7, -1.2, 0.4, 0.7, -1, -0.4, 1.1, -0.6, -0.4, -0.1)
  mu <- -0.17464359874825311
  fields <- c("exitcode", "lam", "logelr", "wts")
  expect_equal(EL1(z, mu, log.control = list(order = 4), return.weights = TRUE)[fields],
               EL1(z, mu, return.weights = TRUE)[fields], tolerance = 1e-10)
})

test_that("a separating plane certifies the extended logarithm only when its dual is unbounded", {
  z <- cbind(c(0.1, 0.4, -0.3, 0.8, 0.2, -0.5), c(0.3, -0.2, 0.6, 0.1, -0.4, 0.2))
  outside <- EL1(z, mu = c(2, 2), log.control = list(order = 4))
  expect_equal(outside[c("exitcode", "logelr")], list(exitcode = 5L, logelr = -Inf))
  expect_lt(outside$iter, 5)
  # A Taylor branch above upper bounds the dual, which then has a finite optimum outside the hull.
  bounded <- EL1(z, mu = c(2, 2), log.control = list(order = 4, upper = 2))
  expect_true(bounded$exitcode == 0L && is.finite(bounded$logelr))
})
