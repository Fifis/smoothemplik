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
  for (method in list(ExGEL1, ExGEL2)) {
    for (gamma in c("ET", "HD")) {
      # The requested level lies beyond the entire finite interior score.
      # The splice must be moved inwards so the directional derivatives exist.
      fit <- method(z, c(-10, 0, 10), gamma = gamma, exgel.control = control)
      expect_true(all(is.finite(fit)))
      expect_true(all(fit[c(1L, 3L)] < fit[2L]))
      expect_true(all(attr(fit, "xlim") > min(z) & attr(fit, "xlim") < max(z)))
    }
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
  targets <- cbind(c(0.89, 0.95, 0.999999, 1.000001, 1.1), 0)
  for (method in list(ExGEL1, ExGEL2)) {
    # Feasible and infeasible targets on this ray must use the same splice.
    fit <- method(z, targets, gamma = "ET", exgel.control = list(fmax = 100))
    expect_true(all(is.finite(fit)))
    expect_true(all(diff(fit) <= 0))
    expect_lt(abs(fit[4L] - fit[3L]), 1e-4)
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
