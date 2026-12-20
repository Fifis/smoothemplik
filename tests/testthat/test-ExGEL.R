test_that("ExGEL uses the requested exact estimator and the left radial slope", {
  z <- c(-2, -1, 0, 1, 3)
  ct <- c(2, 1, 3, 5, 2)
  limits <- c(-0.75, 1.5)
  target <- c(-1.25, 0.5)
  control <- list(xlim = limits)
  for (gamma in c(-0.5, 0, 0.4)) {
    # The native derivative points away from the weighted mean on either ray.
    # On the left that is the opposite of the derivative in the data coordinate.
    left <- CR(z, mu = limits[1L], ct = ct, gamma = gamma, deriv = TRUE)
    exact <- CR(z, mu = target[2L], ct = ct, gamma = gamma)$logelr
    dx <- target[1L] - limits[1L]
    predicted <- left$logelr + dx * (-left$deriv[1L] + dx * left$deriv[2L]/2)
    fit <- ExGEL1(z, target, gamma = gamma, ct = ct, exgel.control = control)
    expect_equal(as.numeric(fit), c(predicted, exact), tolerance = 1e-10)
  }
  expect_equal(ExGEL1(z, target, gamma = "HD", ct = ct), ExGEL1(z, target, gamma = -0.5, ct = ct))
  expect_equal(ExGEL2(z, target, gamma = "ET", ct = ct), ExGEL2(z, target, gamma = 0, ct = ct))
  expect_error(ExGEL1(z, target, gamma = "EuL"), "Euclidean")
  expect_error(ExGEL2(z, target, gamma = 1), "Euclidean")
})

test_that("A finite score at the hull does not prevent extrapolation", {
  z <- c(-2, -1, 0, 1, 3)
  control <- list(fmax = 1000)
  # ET and HD have finite scores at the hull, so the requested level lies beyond the entire
  # interior score. The splice must be moved inwards so the directional derivatives exist.
  for (fit in list(ExGEL1(z, c(-10, 0, 10), gamma = "ET", exgel.control = control),
                   ExGEL2(z, c(-10, 0, 10), gamma = "HD", exgel.control = control))) {
    expect_true(all(is.finite(fit)) && all(fit[c(1L, 3L)] < fit[2L]))
    expect_true(all(attr(fit, "xlim") > min(z) & attr(fit, "xlim") < max(z)))
  }
})

test_that("Multivariate ExGEL keeps the effective positive-weight support", {
  z <- rbind(c(-2, -1), c(-1, 3), c(0, 1), c(1, -2), c(2, 1))
  targets <- rbind(colMeans(z), c(8, -8))
  for (method in list(ExGEL1, ExGEL2)) {
    fit <- method(z, targets, gamma = "HD")
    padded <- method(rbind(z, c(NA_real_, NA_real_)), targets, gamma = "HD", ct = c(rep(1, nrow(z)), 0))
    expect_equal(padded, fit)
    expect_equal(fit[1L], 0, tolerance = 1e-12)
    expect_true(is.finite(fit[2L]) && fit[2L] < 0)
  }
})

test_that("A multivariate fallback splice continues across the hull", {
  z <- as.matrix(expand.grid(x = c(-1, 1), y = c(-1, 1)))
  targets <- cbind(c(0.95, 0.999999, 1.000001, 1.1), 0)
  for (method in list(ExGEL1, ExGEL2)) {
    # Feasible and infeasible targets on this ray must use the same splice.
    fit <- method(z, targets, gamma = "ET", exgel.control = list(fmax = 100))
    expect_true(all(is.finite(fit)))
    expect_true(all(diff(fit) <= 0))
    expect_lt(abs(fit[3L] - fit[2L]), 1e-4)
  }
})

test_that("Extrapolation uses the processed count scale and transformed score", {
  z <- c(-2, -1, 0.3, 1, 3)
  ct <- c(2, 1, 3, 5, 2)
  mu <- c(-2.2, -0.4, 0.8, 4)
  control <- list(xlim = c(-0.65, 1.45))
  raw <- ExGEL1(z, mu, gamma = "ET", ct = ct, exgel.control = control)
  normalised <- ExGEL1(z, mu, gamma = "ET", ct = ct, exgel.control = control,
                       weight.control = list(renormalise = TRUE))
  prepared <- ExGEL1(z, mu, gamma = "ET", ct = ct / sum(ct), exgel.control = control,
                     weight.control = getFromNamespace("gelPreparedCounts", "smoothemplik"))
  expect_equal(as.numeric(normalised), as.numeric(raw) / sum(ct), tolerance = 1e-10)
  expect_equal(prepared, normalised, tolerance = 1e-10)

  halve <- function(fit, total) {
    expect_equal(total, sum(ct))
    fit$logelr <- fit$logelr / 2
    fit$deriv <- fit$deriv / 2
    fit
  }
  transformed <- ExGEL1(z, mu, gamma = "ET", ct = ct, exgel.control = control, .score.transform = halve)
  expect_equal(as.numeric(transformed), as.numeric(raw) / 2, tolerance = 1e-10)
})

test_that("The quartic level search can reach beyond the convex hull", {
  z <- -2:2
  mu <- 2.3
  for (method in list(ExGEL1, ExGEL2)) {
    fit <- method(z, mu, .quartic = TRUE, exgel.control = list(fmax = 1000))
    expect_equal(as.numeric(fit), QEL(z, mu)$logelr, tolerance = 1e-9)
  }
})


test_that("both splices place the automatic splice points by the same gap rule", {
  limits <- list(c(1.05, 1.95), c(1.1, 2.9), c(1.15, 4.85), c(1.1, 4.9), c(1.5, 6.5), c(2, 9))
  samples <- list(1:2, 1:3, c(1:3, 5), 1:5, 1:7, 1:10)
  for (method in list(ExGEL1, ExGEL2)) {
    expect_equal(lapply(samples, function(s) attr(method(s, 0), "xlim")), limits)
    # Under strongly unequal counts the splice moves halfway towards the weighted mean.
    wm <- weighted.mean(1:5, c(100, 1, 1, 1, 1))
    expect_equal(c(attr(method(1:5, 0, ct = c(100, 1, 1, 1, 1)), "xlim")[1], attr(method(1:5, 9, ct = c(1, 1, 1, 1, 100)), "xlim")[2]),
                 c(1 + (wm - 1) / 2, 6 - wm + (wm - 1) / 2))
  }
})


test_that("collinear moments are extrapolated in their span as in one dimension", {
  # EL is affine invariant, so on the span of (x, 2x) both splices reduce to the scalar continuation.
  x <- c(-2, -1, 0.5, 1, 3, 4)
  mu <- c(-3, 0.5, 6)
  X <- rbind(c(-1, 0), c(1, 0), c(0, 1), c(0, -1), c(2, 3), c(-2, -3))
  for (method in list(ExGEL1, ExGEL2)) {
    expect_equal(method(cbind(x, 2 * x), cbind(mu, 2 * mu), lambda.init = c(0, 0)),
                 as.numeric(method(x, mu, exgel.control = list(fmax = qchisq(0.999, 1)))), tolerance = 1e-10)
    expect_error(method(cbind(x, 2 * x), c(0, 1)), "affine span")
    expect_error(method(rep(1, 4), 0), "at least two unique observations")
    expect_identical(method(X, c(0, 0)), 0)  # The exact weighted mean
  }
})


test_that("the extrapolators validate their data, targets, and controls", {
  set.seed(1)
  X <- matrix(rnorm(15), ncol = 3)
  x <- c(-2, -1, 0.5, 1, 3, 4)
  for (method in list(ExGEL1, ExGEL2)) {
    expect_error(method(X, exgel.control = list(xlim = c(-1, 1))), "only xlim='auto'")
    expect_error(method(X, mu = matrix(0, ncol = 1)), "mu must have d")
    expect_lt(method(X, mu = matrix(0, ncol = 3)), 0)
    expect_equal(method(X, mu = colMeans(X)), 0, tolerance = 1e-12)
  }
  expect_error(ExGEL1(x, c(0, NA)), "finite numeric targets")
  expect_error(ExGEL1(cbind(x, x^2), 1:3), "multiple of the sample dimension")
  expect_error(ExGEL1(x, 0, exgel.control = list(fmax = 1:2)), "one numeric value")
  expect_error(ExGEL1(x, 0, exgel.control = list(fmax = -1)), "positive, finite cut-off")
  expect_error(ExGEL1(x, 0, exgel.control = list(xlim = c(1, 1))), "two distinct finite numeric limits")
  expect_error(ExGEL1(numeric(0), 0), "non-empty numeric")
  expect_error(ExGEL1(x, 0, .score.transform = 1), "must be a function")
  expect_error(ExGEL1(c(x, NA), 0), "finite observations on the positive-weight support")
  # A missing probability or degrees of freedom falls back to the 0.999 quantile in the effective dimension.
  expect_equal(ExGEL1(cbind(x, x^2), c(1, 30), exgel.control = list(p = NA, df = NA)),
               ExGEL1(cbind(x, x^2), c(1, 30), exgel.control = list(fmax = qchisq(0.999, 2))))
})


test_that("a high fixed EL cut-off does not move inside the requested agreement region", {
  z <- c(-1, -1, 2)
  target <- c(1.99, -0.5, 0, 1.3, 1.8)
  exact <- vapply(target, function(mu) -2 * EL0(z, mu = mu)$logelr, numeric(1L))
  square <- as.matrix(expand.grid(x = c(-1, 1), y = c(-1, 1)))
  expect_gt(exact[1L], 15)
  for (method in list(ExGEL1, ExGEL2)) {
    fit <- -2 * method(z, target, exgel.control = list(fmax = 100))
    expect_equal(as.numeric(fit), exact, tolerance = 1e-10)
    expect_gt(fit[1L], 15)
    high <- list(fmax = 1e6)
    exact.only <- method(z, 1.99, exgel.control = high)
    expect_equal(-2 * as.numeric(exact.only), exact[1L], tolerance = 1e-10)
    expect_true(is.na(attr(exact.only, "xlim")[2L]))
    expect_error(method(z, c(1.99, 2), exgel.control = high), "verify the requested EL cut-off")
    expect_equal(method(square, c(0.625, 0.125), exgel.control = high), EL1(square, c(0.625, 0.125))$logelr)
    expect_error(method(square, c(1.5, 0.125), exgel.control = high), "verify the requested EL cut-off")
  }
})


test_that("both continuations use a verified EL cut and stay above its level in the tail", {
  z <- c(-1, -1, 2)
  cut <- -2 * EL0(z, mu = 1.3)$logelr
  for (method in list(ExGEL1, ExGEL2)) {
    fit <- method(z, c(1.99, 1.29, 1.3, 1.31, 2.5), exgel.control = list(fmax = cut))
    expect_equal(attr(fit, "xlim")[2L], 1.3, tolerance = 1e-8)
    expect_equal(as.numeric(fit[2:3]), vapply(c(1.29, 1.3), function(mu) EL0(z, mu = mu)$logelr, numeric(1L)),
                 tolerance = 1e-10)
    expect_true(all(-2 * fit[c(1, 4, 5)] > cut))

    # A change of measurement units preserves the exact score and cut location.
    transformed <- method(5 + 2^8*z, 5 + 2^8*c(1.99, 1.29, 1.3, 1.31, 2.5), exgel.control = list(fmax = cut))
    expect_equal(as.numeric(transformed), as.numeric(fit), tolerance = 1e-8)
    expect_equal((attr(transformed, "xlim")[2L] - 5) / 2^8, 1.3, tolerance = 1e-8)
  }
})
