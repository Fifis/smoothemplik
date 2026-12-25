test_that("HD has the analytical fit of two observations from any start", {
  z <- c(-1, 1)
  ct <- c(3, 1)
  mu <- 0.25
  p <- c(1 - mu, 1 + mu) / 2
  root <- sqrt(ct / 4 / p)
  expected <- list(exitcode = 0L, lam = -diff(root) / sum(p * root), wts = p,
                   logelr = -2 * sum((sqrt(4 * p) - sqrt(ct))^2), deriv = c(4 * diff(root), -sum(root / p)))
  fit <- function(start) HD(z, mu, ct, lambda.init = start, return.weights = TRUE, deriv = TRUE)[names(expected)]
  expect_equal(list(fit(0), fit(20)), list(expected, expected))  # The second start is outside the domain of the tilt
  # Close to the end of the hull, a flat objective must still meet the moment condition.
  expect_equal(HD(z, 0.975, ct = c(50, 1), return.weights = TRUE)$wts, c(0.0125, 0.9875))
})

test_that("every estimator distinguishes the weighted mean from a nearby target", {
  z <- c(-3, 2)
  ct <- c(2, 3)
  # Rounding makes the mean of the scaled moments non-zero, but a small, genuine shift must still have curvature.
  derivatives <- function(mu) {
    cbind(HD(z, mu, ct, deriv = TRUE)$deriv, ET(z, mu, ct, deriv = TRUE)$deriv, QEL(z, mu, ct, deriv = TRUE)$deriv,
          CR(z, mu, ct, 0.6, deriv = TRUE)$deriv, CR(z, mu, ct, 0.6, upper = 5, deriv = TRUE)$deriv)
  }
  expect_equal(derivatives(0), matrix(0, 2, 5))
  expect_equal(derivatives(3 * 2^-42)[2, ], rep(-5 / weighted.mean(z^2, ct), 5))
})

test_that("HD in two dimensions satisfies the first-order conditions in any units", {
  z <- rbind(a = c(-1, -1), b = c(1, -1), c = c(-1, 1), d = c(1, 1), e = c(9, -9))
  ct <- c(6, 2, 3, 1, 0)
  mu <- c(0.15, -0.1)
  units <- c(1e4, 1e-4)
  fit <- HD(as.data.frame(sweep(z, 2, units, "*")), mu * units, ct, return.weights = TRUE, deriv = TRUE)
  tilt <- (1 - drop(sweep(z, 2, mu) %*% (fit$lam * units)) / 2)^-2
  expect_equal(list(fit$wts, colSums(fit$wts * z), fit$logelr),
               list(prop.table(ct * tilt), mu, -2 * sum((sqrt(12 * fit$wts) - sqrt(ct))^2)))

  # Differentiate the score along the ray from the weighted mean.
  ray <- mu - colSums(ct * z) / 12
  ray <- ray / sqrt(sum(ray^2))
  score <- sapply(c(-1, 0, 1) / 1000,
                  function(h) HD(z, mu + h * ray, ct, weight.control = list(renormalise = TRUE))$logelr)
  expect_equal(HD(z, mu, ct, deriv = TRUE)$deriv, 12 * c(diff(score[c(1, 3)]) * 500, sum(score * c(1, -2, 1)) * 1e6),
               tolerance = 1e-5)
})

test_that("HD requires an interior target relative to the span of the observations", {
  z <- rbind(c(0, 0), c(2, 0), c(0, 2), c(2, 2))
  ct <- c(2, 1, 1, 0)
  # Outside the hull but inside the coordinate box, on a coordinate face, and on the oblique face
  fits <- lapply(list(c(1.25, 1.25), c(0, 0.5), c(1, 1)),
                 function(mu) HD(z, mu, ct, deriv = TRUE)[c("exitcode", "logelr", "deriv")])
  expect_equal(fits, rep(list(list(exitcode = 5L, logelr = -Inf, deriv = c(NA_real_, NA))), 3))
  capture.output(expect_warning(fit <- HD(cbind(z, 7), c(0.6, 0.5, 7), ct, return.weights = TRUE, deriv = TRUE,
                                          newton.control = list(verbose = TRUE)), "second directional"))
  expect_equal(fit$wts, c(0.45, 0.3, 0.25, 0))
})
