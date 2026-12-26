test_that("EL0 and EL1 have the analytical fit of two observations, also with a shift", {
  z <- c(-1, 1)
  ct <- c(3, 1)
  p <- c(0.375, 0.625)  # The only probabilities with mean 0.25
  dp <- c(-0.5, 0.5)
  for (method in list(EL0, EL1)) {
    fit <- method(z, mu = 0.25, ct = ct, return.weights = TRUE, deriv = TRUE)
    expect_equal(fit[c("exitcode", "lam", "wts", "logelr", "deriv")],
                 list(exitcode = 0L, lam = -0.8, wts = p, logelr = sum(ct * log(4 * p / ct)),
                      deriv = c(sum(ct * dp / p), -sum(ct * (dp / p)^2))))
    # 1 + s + lam * z = (1 + s) * (1 + lam0 * z)
    shifted <- method(z, mu = 0.25, ct = ct, shift = 0.3, return.weights = TRUE)
    expect_equal(shifted[c("exitcode", "lam", "wts", "logelr")],
                 list(exitcode = 0L, lam = -0.8 * 1.3, wts = p / 1.3, logelr = fit$logelr - 4 * log(1.3)))
  }
  # EL0 differentiates in the data coordinate, and EL1 along the ray from the weighted mean, here pointing left.
  expect_equal(EL1(z, -0.75, ct, deriv = TRUE)$deriv, EL0(z, -0.75, ct, deriv = TRUE)$deriv * c(-1, 1))
  # Close to the weighted mean, rounding 1 + lam * z would leave a relative error of order eps / mu^2.
  scores <- c(EL0(z, 1e-5)$logelr, EL1(z, 1e-5)$logelr, EL1(z, 1e-5, log.control = list(order = 4))$logelr)
  expect_equal(scores / log1p(-1e-10), c(1, 1, 1))
})

test_that("the pseudo-logarithm is finite outside the hull and harmless inside it", {
  z <- c(-3, 1, 2, 4)
  mu <- c(-4, -2.5, 0.5, 3.5, 5)
  score <- function(method, ...) sapply(mu, function(m) method(z, mu = m, ...)$logelr)
  owen <- list(order = 2, lower = 0.25, upper = 2)
  expect_equal(score(EL1, log.control = owen), score(EL0, log.control = owen))
  expect_true(all(is.finite(score(EL0, log.control = owen))))
  # Inside the hull, no tilt is below the default threshold 1 / n (Owen, 2001, Section 3.14).
  # Outside it, the dual of the extended logarithm is unbounded unless there is an upper threshold, too.
  expect_equal(score(EL1, log.control = list(order = 4)), score(EL0))
})

test_that("targets on, outside, and close to the hull are told apart for every power", {
  diamond <- rbind(c(1, 0), c(0, 1), c(-1, 0), c(0, -1))
  methods <- list(EL1, ET, HD, function(...) CR(..., gamma = -0.75), function(...) CR(..., gamma = 0.6))
  targets <- rbind(vertex = c(1, 0), face = c(0.5, 0.5), inside = c(0.5 - 2^-40, 0.5), outside = c(0.5 + 2^-49, 0.5),
                   far = c(0.9, 0.9))
  codes <- apply(targets, 1, function(mu) sapply(methods, function(method) method(diamond, mu)$exitcode))
  # Only positive powers can put all the mass on a vertex or a face.
  expect_equal(codes, cbind(vertex = c(5, 5, 5, 5, 0), face = c(5, 5, 5, 5, 0), inside = 0, outside = 5, far = 5))
  # Observations without counts do not enlarge the hull, and the verdict does not wait for the optimiser.
  # The first target lies on an oblique face, closer to one end, and the normal is not the direction of the mean.
  # The last one is outside the hull but inside its bounding box.
  oblique <- cbind(c(-10, -1, 3, -1, -10, 5), c(-2, -3, 9, 5, 1, -5))
  expect_equal(c(EL1(oblique, ct = c(1, 1, 1, 1, 1, 0), newton.control = list(itermax = 1))$exitcode,
                 HD(rbind(0, diag(3)), c(3, 3, 2) / 8)$exitcode,
                 EL1(diamond, c(0.9, 0.9), shift = 0.3, return.weights = TRUE)$exitcode), c(5, 5, 5))

  # Symmetry and the moments determine the probabilities near a face for every power, in any units, and with a shift.
  gap <- 2^-20
  p <- c(1 - gap, 1 - gap, gap, gap) / 2
  expect_equal(sapply(methods, function(method) method(diamond, c(0.5, 0.5) - gap, return.weights = TRUE)$wts),
               matrix(p, 4, 5))
  units <- c(2^-30, 2^30)
  score <- function(shift) EL1(sweep(diamond, 2, units, "*"), (0.5 - gap) * units, shift = shift)$logelr
  expect_equal(c(score(0), score(0.3)), sum(log(4 * p)) - 4 * log(c(1, 1.3)))
  almost.collinear <- rbind(c(1, 1), c(0, 2^-24))
  expect_equal(EL1(diamond %*% almost.collinear, c(1, 2) %*% almost.collinear / 8)$logelr,
               EL1(diamond, c(1, 2) / 8)$logelr)
})

test_that("collinear moments and negligible counts are resolved as far as the data allow", {
  # On the line (x, 4 * x), the ray is sqrt(17) times longer than that of x.
  x <- -2:2
  line <- cbind(x, 4 * x)
  fit <- EL1(line, c(0.5, 2), shift = 0.1, deriv = TRUE, return.weights = TRUE)
  scalar <- EL1(x, 0.5, shift = 0.1, deriv = TRUE, return.weights = TRUE)
  expect_equal(list(fit$wts, fit$logelr, fit$deriv * sqrt(17)^(1:2)), list(scalar$wts, scalar$logelr, scalar$deriv))
  # Redundant moments leave the fit unchanged, although rounding moves the points off their line, and the target
  # off the line and the constant. In large samples, a computed target has larger errors. The last one is truly off.
  redundant <- cbind((1000 + x %o% 1:6) / 7, 0.3)
  target <- c((1000 + 1.5 * 1:6) / 7, 0.1 + 0.2)
  large <- EL1(redundant[rep(1:5, 1000), ], target * (1 + 100 * .Machine$double.eps))
  off <- target + c(0, 0, 0, 0, 0, 1e-9, 0)
  expect_equal(c(EL1(redundant, target)$logelr, large$logelr / 1000, ET(redundant, off)$exitcode),
               c(rep(EL1(x, 1.5)$logelr, 2), 5))
  # A probability lost in rounding matters only if the others do not span the moment space. The last fit overflows.
  diamond <- rbind(c(1, 0), c(0, 1), c(-1, 0), c(0, -1))
  code <- function(...) EL1(..., weight.control = list(tolerance = 0))$exitcode
  expect_equal(c(code(x, 1, c(1e-16, 1, 1, 1, 1)), code(diamond, ct = c(1, 1e-16, 1, 1e-16)),
                 code(c(-1e300, 1e300), ct = c(1e-300, 1e300))), c(0, 3, 3))
})

test_that("bounded EL has the analytical fit once a binding bound fixes one probability", {
  z <- cbind(c(a = 0, b = 77, c = 1, d = 2))
  ct <- c(0.03, 0, 0.47, 0.5)
  check <- function(p, dp, ...) {
    # The row without a count needs no valid bound. A premature stop is refined.
    fit <- EL1(z, 0.76, ct, return.weights = TRUE, deriv = TRUE, newton.control = list(ftol = 10), ...)
    expect_equal(fit[c("exitcode", "wts", "logelr", "deriv")],
                 list(exitcode = 0L, wts = p, logelr = sum(ct * log(p / ct), na.rm = TRUE),
                      deriv = c(sum(ct * dp / p, na.rm = TRUE), -sum(ct * (dp / p)^2, na.rm = TRUE))))
  }
  check(c(a = 0.3, b = 0, c = 0.64, d = 0.06), dp = c(0, 0, 1, -1), upper = c(10, 0, Inf, Inf))
  check(c(a = 0.49, b = 0, c = 0.26, d = 0.25), dp = c(1, 0, -1, 0), lower = c(0, 2, 0, 0.5), upper = 100)

  free <- EL1(z, 0.76, ct, return.weights = TRUE)
  expect_identical(EL1(z, 0.76, ct, lower = 0, upper = Inf, return.weights = TRUE), free)
  expect_equal(EL1(z, 0.76, ct, upper = 100, return.weights = TRUE)$wts, free$wts)

  # The bounds can be too tight for the mass, for the moment, or, though each
  # margin is attainable, for both coordinates at once.
  square <- rbind(c(0, 0), c(0, 1), c(1, 0), c(1, 1))
  expect_equal(c(EL1(z, 0.76, ct, upper = 0.99)$exitcode, EL1(z, 0.74, ct, lower = 0.1, upper = 10)$exitcode,
                 EL1(square, c(0.7, 0.7), lower = 0.1, upper = c(Inf, Inf, Inf, 1.2))$exitcode,
                 EL1(z, 0.76, ct, upper = c(10, 0, Inf, Inf), newton.control = list(itermax = 1))$exitcode),
                 c(6, 6, 6, 1))
})

test_that("EL1 reports unfinished, unverified, and infeasible fits and validates its arguments", {
  x <- c(-2, -1, 0.5, 1, 3)
  expect_warning(far <- EL1(x, 5, deriv = TRUE, newton.control = list(verbose = TRUE)), "coordinate bounds")
  fits <- list(EL1(x, 0.2, deriv = TRUE, newton.control = list(itermax = 1)),
               EL1(x, 0.2, deriv = TRUE, newton.control = list(itermax = 1, gradtol = 10)), far)
  expect_equal(lapply(fits, "[", c("exitcode", "logelr", "deriv")),
               lapply(c(1L, 3L, 5L), function(code) list(exitcode = code, logelr = -Inf, deriv = c(NA_real_, NA))))
  expect_error(EL1(x, 1:2), "length of mu")
  expect_error(EL1(x, lower = 1:2), "length one or the number of observations")
  expect_error(EL1(x, lower = 2, upper = 1), "lower <= upper")
  expect_error(EL1(x, shift = 0.1, upper = 2), "unshifted")
  expect_error(EL1(x, log.control = list(order = 4, lower = 1:2)), "length of lower")
})
