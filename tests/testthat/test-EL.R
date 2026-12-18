test_that("adjusted GEL is ordinary GEL on the sample augmented by the published pseudo-points", {
  x <- c(-1, 0.5, 2, 3, 4.5, 6)
  # Chen, Variyath & Abraham (2008): mu - max(1, log(n)/2) (xbar - mu), finite even outside the hull.
  for (type in c("EL", "ET", "CR")) {
    args <- c(list(z = x, mu = -3, type = type, return.weights = TRUE), if (type == "CR") list(gamma = 0.6))
    fit <- do.call(GEL, c(args, chull.fail = "adjusted"))
    args$z <- c(x, attr(fit, "point1"))
    expect_equal(attr(fit, "point1"), -3 - max(1, log(6) / 2) * (mean(x) + 3))
    expect_equal(fit[c("logelr", "wts")], do.call(GEL, args)[c("logelr", "wts")])
    expect_true(is.finite(fit$logelr) && identical(attr(fit, "method"), if (type == "EL") "EL0" else type))
  }
  # Liu & Chen (2010) replace the factor by half the Bartlett factor.
  expect_equal(attr(GEL(x, mu = 0.2, chull.fail = "adjusted2"), "point1"),
               0.2 - bartlettFactor(x, bias.adj = FALSE) * (mean(x) - 0.2) / 2, ignore_attr = TRUE)
  X <- cbind(1:5, c(4, 7, 3, 9, 1))
  expect_gt(sum(attr(GEL(X, mu = c(0, 0), chull.fail = "adjusted"), "point1")^2),
            sum(attr(GEL(X, mu = c(0, 0), chull.fail = "adjusted2"), "point1")^2))

  # Emerson & Owen (2009): the balanced pair is centred at the weighted mean for any counts,
  # and integer counts are equivalent to replication.
  for (ct in list(c(1, 2, 1, 3, 2, 1), c(1.5, 2, 1, 3, 2, 1), c(0.1, 0.3, 0.2, 0.1, 0.2, 0.1))) {
    fit <- GEL(x, ct = ct, mu = 0.2, chull.fail = "balanced")
    expect_equal((attr(fit, "point1") + attr(fit, "point2")) / 2, weighted.mean(x, ct))
  }
  ct <- c(1, 2, 1, 3, 4)
  expect_equal(GEL(X, ct = ct, mu = c(0, 0), chull.fail = "balanced")$logelr,
               GEL(X[rep(1:5, ct), ], mu = c(0, 0), chull.fail = "balanced")$logelr, tolerance = 1e-12)
  expect_error(GEL(x, type = "EuL", chull.fail = "wald"), "Euclidean")
  expect_error(GEL(x, type = "CR", gamma = 1, chull.fail = "adjusted"), "Euclidean")
})


test_that("GEL routes weighted extrapolation with the selected power and splice controls", {
  z <- c(-2, -1, 0, 1, 3)
  ct <- c(2, 1, 3, 5, 2)
  mu <- 3.1
  control <- list(xlim = c(-1.7, 2.4))
  earlier <- list(xlim = c(-0.75, 1.5))
  methods <- list(taylor = ExGEL1, wald = ExGEL2)

  # This exterior target is close enough to the hull for both controls to affect the continuation.
  routed <- vapply(names(methods), function(splice) {
    GEL(z, mu = mu, ct = ct, type = "CR", chull.fail = splice, gamma = 0.6, exgel.control = control)$logelr
  }, 0)
  exact <- vapply(methods, function(fit) as.numeric(fit(z, mu, gamma = 0.6, ct = ct, exgel.control = control)), 0)
  alternative <- vapply(methods, function(fit) as.numeric(fit(z, mu, gamma = 0.6, ct = ct, exgel.control = earlier)), 0)
  expect_equal(routed, exact, tolerance = 1e-10)
  expect_true(all(is.finite(routed) & abs(routed - alternative) > 0.1))

  # The established presets and a named power use the corresponding extrapolator.
  presets <- c(
    EL = GEL(z, mu = mu, ct = ct, type = "EL1", chull.fail = "taylor", exgel.control = control)$logelr,
    ET = GEL(z, mu = mu, ct = ct, type = "ET", chull.fail = "wald", exgel.control = control)$logelr,
    HD = GEL(z, mu = mu, ct = ct, type = "HD", chull.fail = "taylor", exgel.control = control)$logelr,
    named = GEL(z, mu = mu, ct = ct, type = "CR", chull.fail = "wald", gamma = "HD", exgel.control = control)$logelr
  )
  expect_equal(presets, c(
    EL = as.numeric(ExGEL1(z, mu, ct = ct, gamma = "EL", type = "EL1", exgel.control = control)),
    ET = as.numeric(ExGEL2(z, mu, ct = ct, gamma = "ET", exgel.control = control)),
    HD = as.numeric(ExGEL1(z, mu, ct = ct, gamma = "HD", exgel.control = control)),
    named = as.numeric(ExGEL2(z, mu, ct = ct, gamma = "HD", exgel.control = control))
  ), tolerance = 1e-10)
  expect_error(GEL(z, type = "CR", gamma = "foo", chull.fail = "taylor"), "finite numeric power or one of")
})


test_that("GEL validates its data, shifts, and options on the retained count support", {
  fit <- GEL(c(-2, NA, 1, 3), ct = c(1, 0, 2, 1), chull.fail = "adjusted", return.weights = TRUE)
  subset <- GEL(c(-2, 1, 3), ct = c(1, 2, 1), chull.fail = "adjusted", return.weights = TRUE)
  expect_equal(fit$logelr, subset$logelr)
  expect_equal(fit$wts, append(subset$wts, 0, after = 1L))
  expect_error(GEL(c(-2, NA, 1, 3)), "Non-finite observations")

  # Only the EL and Euclidean solvers have a shift; the adjustments and the similarity map do not.
  x <- c(-1, 0.5, 2, 3, 4.5, 6)
  expect_equal(GEL(x, mu = 0.2, shift = 0.3)$logelr, EL0(x, mu = 0.2, shift = 0.3)$logelr)
  expect_error(GEL(x, type = "ET", shift = 0.3), "does not support a non-zero shift")
  expect_error(GEL(x, chull.fail = "adjusted", shift = 0.3), "not implemented for adjusted GEL")
  expect_error(GEL(x, chull.fail = "extended", shift = 0.3), "unavailable with the similarity mapping")
  expect_error(GEL(numeric(0)), "must not be empty")
  expect_error(GEL(x, mu = NA), "mu must be finite")
  expect_error(GEL(cbind(x, x^2), mu = 1), "length of mu")
  expect_error(GEL(cbind(x, x^2), type = "EL0"), "Only one-dimensional")
  expect_error(GEL(x, scale = NA), "scale must be TRUE or FALSE")
  expect_equal(GEL(x, mu = 0.2, type = "EL1")$logelr, EL0(x, mu = 0.2)$logelr)
  expect_error(EL(cbind(x, x^2), type = "ET"))
})
