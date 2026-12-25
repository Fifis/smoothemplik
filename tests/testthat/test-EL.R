test_that("adjusted GEL is ordinary GEL on the sample augmented by the published pseudo-points", {
  x <- c(-1, 0.5, 2, 3, 4.5, 6)
  # Chen, Variyath & Abraham (2008): the pseudo-point brings any target into the hull.
  point <- -3 - max(1, log(6) / 2) * (mean(x) + 3)
  for (type in c("EL", "ET", "HD")) {
    fit <- GEL(x, mu = -3, type = type, chull.fail = "adjusted", return.weights = TRUE)
    augmented <- GEL(c(x, point), mu = -3, type = type, return.weights = TRUE)
    expect_equal(list(attr(fit, "point1"), fit$wts, fit$logelr), list(point, augmented$wts, augmented$logelr))
  }
  # Liu & Chen (2010) replace the factor by half the Bartlett factor.
  expect_equal(attr(GEL(x, mu = 0.2, chull.fail = "adjusted2"), "point1"),
               0.2 - bartlettFactor(x, bias.adj = FALSE) * (mean(x) - 0.2) / 2, ignore_attr = TRUE)
})

test_that("the pseudo-points of vector moments keep the units, the counts, and the weighted mean", {
  X <- cbind(1:5, 1000 * c(4, 7, 3, 9, 1))
  ct <- c(1, 2, 1, 3, 4)
  for (mode in c("adjusted", "adjusted2", "balanced", "extended"))
    expect_equal(GEL(X, ct, type = "HD", chull.fail = mode)[1:3],
                 GEL(X, ct, type = "HD", chull.fail = mode, scale = FALSE)[1:3])
  # Liu & Chen (2010): the pair adds up to minus half the Bartlett factor times the mean.
  replicated <- X[rep(1:5, ct), ]
  fit <- GEL(X, ct, chull.fail = "adjusted2")
  expect_equal(attr(fit, "point1") + attr(fit, "point2"),
               -colMeans(replicated) * c(bartlettFactor(X, ct, bias.adj = FALSE)) / 2)
  # Emerson & Owen (2009): the first point lies 1.6 standard deviations from the target, the pair is centred at the
  # weighted mean, and integer counts are equivalent to replication.
  fit <- GEL(X, ct, chull.fail = "balanced")
  expect_equal(c(fit$logelr, mahalanobis(attr(fit, "point1"), 0, cov(replicated))),
               c(GEL(replicated, chull.fail = "balanced")$logelr, 1.6^2))
  fractional <- GEL(X, ct / 20, chull.fail = "balanced")
  expect_equal(list(attr(fit, "point1") + attr(fit, "point2"), attr(fractional, "point1") + attr(fractional, "point2")),
               rep(list(2 * colSums(ct * X) / 11), 2))
  expect_error(GEL(c(1e200, -1, 3), chull.fail = "balanced"), "their coordinates are not finite")
})

test_that("GEL passes the power, the counts, and the splices to both extrapolators", {
  z <- c(-2, -1, 0, 1, 3)
  ct <- c(2, 1, 3, 5, 2)
  control <- list(xlim = c(-1.7, 2.4))
  routed <- function(type, chull.fail, ...) {
    GEL(z, ct, 3.1, type = type, chull.fail = chull.fail, exgel.control = control, ...)$logelr
  }
  direct <- function(method, gamma, ...) as.numeric(method(z, 3.1, gamma, ct = ct, exgel.control = control, ...))
  expect_equal(c(routed("EL1", "taylor"), routed("ET", "wald"), routed("HD", "taylor"),
                 routed("CR", "taylor", gamma = 0.6), routed("CR", "wald", gamma = "HD")),
               c(direct(ExGEL1, "EL", type = "EL1"), direct(ExGEL2, "ET"), direct(ExGEL1, "HD"), direct(ExGEL1, 0.6),
                 direct(ExGEL2, "HD")))
})

test_that("EL and GEL use the retained observations only and validate their options", {
  x <- c(-1, 0.5, 2, 3, 4.5, 6)
  X <- cbind(x, x^2)
  fit <- GEL(c(-2, NA, 1, 3), ct = c(1, 0, 2, 1), chull.fail = "adjusted", return.weights = TRUE)
  subset <- GEL(c(-2, 1, 3), ct = c(1, 2, 1), chull.fail = "adjusted", return.weights = TRUE)
  expect_equal(fit[c("logelr", "wts")], list(logelr = subset$logelr, wts = append(subset$wts, 0, after = 1)))
  expect_equal(list(EL(x, mu = 0.2, shift = 0.3), EL(X, mu = c(2, 9))$logelr),
               list(EL0(x, mu = 0.2, shift = 0.3), EL1(X, mu = c(2, 9))$logelr), ignore_attr = TRUE)
  expect_error(GEL(numeric(0)), "must not be empty")
  expect_error(GEL(c(x, NA)), "Non-finite observations")
  expect_error(GEL(X, mu = 1), "length of mu")
  expect_error(GEL(x, type = "ET", shift = 0.3), "does not support a non-zero shift")
  expect_error(GEL(x, type = "CR", gamma = "EEL", chull.fail = "taylor"), "one of 'EL', 'ET', 'HD', or 'EuL'")
})
