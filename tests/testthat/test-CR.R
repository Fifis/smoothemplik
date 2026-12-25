# The log-ratio for given probabilities is minus their Cressie--Read divergence from the counts.
exactScore <- function(p, ct, gamma) {
  -sum(ct) * sum(p * ((sum(ct) * p / ct)^gamma - 1)) / (gamma * (gamma + 1))
}

test_that("CR has the analytical fit of two observations for every power", {
  z <- c(-1, 2)
  ct <- c(2, 3)
  # The target 0.2 determines both probabilities. The ray from the weighted mean 0.8 to it points left.
  p <- c(0.6, 0.4)
  dp <- c(1, -1) / 3
  r <- 5 * p / ct
  powers <- c(-2.2, -0.7, 0.6, 2.4)
  fits <- sapply(powers, function(gamma) {
    unlist(CR(z, 0.2, ct, gamma = gamma, return.weights = TRUE, deriv = TRUE)[c("exitcode", "wts", "logelr", "deriv")])
  })
  exact <- sapply(powers, function(gamma) {
    c(0, p, exactScore(p, ct, gamma), -5 * sum(dp * r^gamma) / gamma, -25 * sum(dp^2 * r^(gamma - 1) / ct))
  })
  expect_equal(fits, exact, ignore_attr = TRUE)

  # The score is continuous in the power at its two limits, EL and ET.
  near <- sapply(c(-1 - 1e-9, -1 + 1e-9, -1e-9, 1e-9), function(gamma) CR(z, 0.2, ct, gamma = gamma)$logelr)
  expect_equal(near, rep(c(sum(ct * log(r)), -sum(ct * r * log(r))), each = 2))
  # The counts may differ by 300 orders of magnitude or be minute, and the score may exceed the range of numbers.
  extreme <- function(...) CR(..., weight.control = list(tolerance = 0))$logelr
  expect_equal(c(extreme(c(-1000, 0.1), 0, c(1e-300, 1), 0.01), extreme(z, 0.2, c(1e-300, 1), 1.2),
                 extreme(c(-1, 2, 3), 1.33333, rep(1e-320, 3), 0.6)),
               c(exactScore(c(0.1, 1000) / 1000.1, c(1e-300, 1), 0.01), -Inf, 0))
})

test_that("CR satisfies the first-order conditions, and bounds that do not bind leave it unchanged", {
  z <- cbind(c(-1.2, 0.4, 2.1, -0.3, 1.7, 0.9, -2, 0.1), c(0.5, 1.3, 0.2, 2.2, 0.8, 1.9, 0.4, 1.1))
  ct <- c(2, 1, 3, 1, 2, 1, 1, 3)
  mu <- c(0.3, 1)
  for (gamma in c(-3, -0.75, 5)) {
    fit <- CR(z, mu, ct, gamma = gamma, shift = 0 * ct, return.weights = TRUE)
    bounded <- CR(z, mu, ct, gamma = gamma, upper = 10, return.weights = TRUE)  # Bounded fits have their own solver
    tilt <- (1 + gamma * drop(sweep(z, 2, mu) %*% fit$lam))^(1 / gamma)
    expect_equal(list(fit$wts, colSums(fit$wts * z), fit$logelr, bounded$wts, bounded$logelr),
                 list(prop.table(ct * tilt), mu, exactScore(fit$wts, ct, gamma), fit$wts, fit$logelr))
  }

  # The optimiser stops on S times the moment residual, and S is small close to the hull boundary.
  z <- c(-1.48, 1.58, -0.96, -0.92, -2, -0.27, -0.32, -0.63, -0.11, 0.43, -0.78, -1.29)
  gap <- c(1e-3, 1e-3, 1e-4)
  probabilities <- mapply(function(gamma, gap) CR(z, max(z) - gap, gamma = gamma, return.weights = TRUE)$wts,
                          c(-0.5, 0.5, 2), gap)
  expect_equal((max(z) - colSums(probabilities * z)) / gap, c(1, 1, 1), tolerance = 1e-6)
})

test_that("positive powers can assign zero probabilities, and no derivative exists across a hull face", {
  # Without the third observation, the first two balance at their midpoint. At the distance t to the left of it,
  # the log-ratio for gamma = 2 is -125 / 6 * ((1 + t)^3 + (1 - t)^3 / 9) plus a constant.
  half <- c(0.5, 0.5, 0)
  ct <- c(1, 3, 6)
  expect_equal(c(CR(c(-1, 1, 10), ct = ct, gamma = 0.5, return.weights = TRUE)[c("wts", "logelr")],
                 CR(c(-1, 1, 10), ct = ct, gamma = 2, return.weights = TRUE,
                    deriv = TRUE)[c("wts", "logelr", "deriv")]),
               list(wts = half, logelr = exactScore(half, ct, 0.5), wts = half, logelr = exactScore(half, ct, 2),
                    deriv = -c(500, 1250) / 9))
  diamond <- rbind(c(1, 0), c(0, 1), c(-1, 0), c(0, -1))
  expect_equal(c(CR(c(0, 1, 2), gamma = 0.6, return.weights = TRUE)["wts"],
                 CR(diamond, mu = c(0.5, 0.5), gamma = 0.6, return.weights = TRUE, deriv = TRUE)[c("wts", "deriv")]),
               list(wts = c(1, 0, 0), wts = c(half, 0), deriv = c(NA_real_, NA)))
  # Along the segment that carries all the mass, the slope still exists.
  segment <- rbind(c(-1, 0), c(1, 0), c(10, 5), c(10, -5))
  expect_equal(is.na(CR(segment, ct = c(1, 3, 3, 3), gamma = 0.5, deriv = TRUE)$deriv), c(FALSE, TRUE))
})

test_that("CR hands the special powers and all their arguments to the established estimators", {
  z <- c(-1, 1, 10)
  ct <- c(1, 3, 6)
  expect_equal(c(lapply(c(-1, -0.5, 0, 1), function(gamma) CR(z, ct = ct, gamma = gamma, return.weights = TRUE)),
                 list(CR(z, ct = ct, gamma = 1, vt = 3:1))),
               list(EL(z, ct = ct, return.weights = TRUE), HD(z, ct = ct, return.weights = TRUE),
                    ET(z, ct = ct, return.weights = TRUE),
                    EuL(z, ct = ct, vt = ct, return.weights = TRUE), EuL(z, ct = ct, vt = 3:1)))
  X <- cbind(c(-1.2, 0.4, 2.1, -0.3, 1.7, 0.9), c(0.5, 1.3, 0.2, 2.2, 0.8, 1.9))
  args <- list(z = X, mu = c(0.3, 1.2), ct = 1:6, lambda.init = c(0.1, -0.1), deriv = TRUE, return.weights = TRUE,
               weight.control = list(renormalise = TRUE), newton.control = list(itermax = 50))
  extra <- list(shift = 0.05, log.control = list(order = 4))
  expect_equal(do.call(CR, c(args, extra, gamma = -1)), do.call(EL1, c(args, extra)), ignore_attr = TRUE)
  expect_equal(do.call(CR, c(args, gamma = -1, quartic = TRUE)), do.call(QEL, args), ignore_attr = TRUE)
})

test_that("CR explains its progress and its failures and rejects the arguments that it would not use", {
  z <- c(-1.5, -0.4, 0.3, 1.1, 2.4, 0.9)
  expect_output(CR(z, 0.2, gamma = 0.6, verbose = TRUE), "Iter 1")
  expect_silent(CR(z, 0.2, gamma = 0.6, verbose = TRUE, newton.control = list(verbose = FALSE)))
  corners <- rbind(c(0, 0), c(2, 0), c(0, 2))
  expect_warning(CR(corners, mu = c(0, 0.5), gamma = -0.7, verbose = TRUE), "on a boundary")
  expect_error(CR(z, gamma = 0.6, extra = TRUE), "Unused CR arguments: extra")
  expect_error(CR(z, gamma = 0.6, shift = 0.1), "Non-zero shift requires gamma = -1")
  expect_error(CR(z, gamma = 1, deriv = TRUE), "does not use")
  # The compiled code relies on the dimensions of its arguments.
  expect_error(CRCPP(corners, 1, c(0, 0), c(0, 0), FALSE, 0.6, list()), "Inconsistent data")
})
