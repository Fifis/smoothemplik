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
  shares <- ExGEL1(z, mu, gamma = "ET", ct = ct / sum(ct), exgel.control = control)
  expect_equal(as.numeric(normalised), as.numeric(raw) / sum(ct), tolerance = 1e-10)
  expect_equal(shares, normalised, tolerance = 1e-10)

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


test_that("an unverified high EL cut-off preserves exact scores and diagnoses a missing splice", {
  methods <- list(ExGEL1, ExGEL2)
  z <- c(-1, -1, 2)
  target <- c(1.99, -0.5, 0, 1.3, 1.8)
  exact <- vapply(target, function(mu) EL0(z, mu = mu)$logelr, numeric(1L))
  fits <- lapply(methods, function(method) as.numeric(method(z, target, exgel.control = list(fmax = 100))))
  expect_equal(fits, rep(list(exact), 2L), tolerance = 1e-10)

  square <- as.matrix(expand.grid(x = c(-1, 1), y = c(-1, 1)))
  high <- list(fmax = 1e6)
  exact.only <- lapply(methods, function(method) {
    fit <- method(z, 1.99, exgel.control = high)
    c(as.numeric(fit), attr(fit, "xlim")[2L], method(square, c(0.625, 0.125), exgel.control = high))
  })
  expect_equal(exact.only, rep(list(c(exact[1L], NA_real_, EL1(square, c(0.625, 0.125))$logelr)), 2L), tolerance = 1e-10)
  needs.cut <- function(expr) tryCatch({
    force(expr)
    FALSE
  }, error = function(e) grepl("verify the requested EL cut-off", conditionMessage(e)))
  diagnosed <- lapply(methods, function(method) {
    c(scalar = needs.cut(method(z, c(1.99, 2), exgel.control = high)),
      vector = needs.cut(method(square, c(1.5, 0.125), exgel.control = high)))
  })
  expect_identical(diagnosed, rep(list(c(scalar = TRUE, vector = TRUE)), 2L))
})


test_that("a verified EL cut preserves its level, the deviance barrier, and affine invariance", {
  methods <- list(ExGEL1, ExGEL2)
  z <- c(-1, -1, 2)
  targets <- c(1.99, 1.29, 1.3, 1.31, 2.5)
  exact <- vapply(targets[2:3], function(mu) EL0(z, mu = mu)$logelr, numeric(1L))
  cut <- -2 * exact[2L]
  fits <- lapply(methods, function(method) method(z, targets, exgel.control = list(fmax = cut)))
  values <- function(fit) c(cut = attr(fit, "xlim")[2L], as.numeric(fit))
  checked <- lapply(fits, function(fit) c(cut = attr(fit, "xlim")[2L], as.numeric(fit[2:3]), above.cut = all(-2 * fit[c(1, 4, 5)] > cut)))
  expect_equal(checked, rep(list(c(cut = 1.3, exact, above.cut = 1)), 2L), tolerance = 1e-10)

  transformed <- lapply(methods, function(method) {
    fit <- method(5 + 2^8*z, 5 + 2^8*targets, exgel.control = list(fmax = cut))
    c(cut = (attr(fit, "xlim")[2L] - 5) / 2^8, as.numeric(fit))
  })
  expect_equal(transformed, lapply(fits, values), tolerance = 1e-8)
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
  for (a in c(1e2, 1e6, 1e10))
    expect_equal(stat(ExGEL2, a), 20 * (1 / mean(s2 / (s2 + (m - a)^2)) - 1), tolerance = 1e-5)
  expect_equal(stat(ExGEL1, 1e10) / 1e20, stat(ExGEL1, 1e6) / 1e12, tolerance = 1e-5)
})
