test_that("EL uses the requested ordinary empirical likelihood solver", {
  z <- cbind(c(-2, -1, 1, 2), c(0, -1, 1, 0))
  expect_identical(attr(EL(z[, 1]), "method"), "EL0")
  expect_identical(attr(EL(z), "method"), "EL1")
  expect_identical(attr(EL(z[, 1], type = "EL1"), "method"), "EL1")
  expect_error(EL(z, type = "ET"))
  expect_error(EL(z, chull.fail = "adjusted"), "unused argument")
})

test_that("Balanced GEL preserves the sample mean and respects integer replication", {
  x <- cbind(1:5, c(4, 7, 3, 9, 1))
  ct <- c(1, 2, 1, 3, 4)
  a <- GEL(x, ct = ct, mu = c(0, 0), chull.fail = "balanced")
  x1 <- attr(a, "point1")
  x2 <- attr(a, "point2")
  expect_equal((x1 + x2) / 2, colSums(x * ct) / sum(ct), tolerance = 1e-12)
  expanded <- GEL(x[rep(seq_len(nrow(x)), ct), ], mu = c(0, 0), chull.fail = "balanced")
  expect_equal(a$logelr, expanded$logelr, tolerance = 1e-12)
})

test_that("Adjusted2 EL is less aggressive than Adjusted", {
  x <- cbind(1:5, c(4, 7, 3, 9, 1))
  el1 <- GEL(x, mu = c(0, 0), chull.fail = "adjusted")
  el2 <- GEL(x, mu = c(0, 0), chull.fail = "adjusted2")
  expect_gt(sum(attr(el1, "point1")^2), sum(attr(el2, "point1")^2))
})

test_that("GEL augments the data before calling each selected estimator", {
  x <- 1:6
  for (type in c("ET", "HD", "CR", "QEL")) {
    args <- if (type == "CR") list(gamma = 0.6) else list()
    fit <- do.call(GEL, c(list(z = x, type = type, chull.fail = "adjusted", return.weights = TRUE), args))
    augmented <- c(x, attr(fit, "point1"))
    ordinary <- do.call(GEL, c(list(z = augmented, type = type, return.weights = TRUE), args))
    expect_equal(fit[c("logelr", "wts")], ordinary[c("logelr", "wts")])
    expect_equal(sum(fit$wts * augmented), 0, tolerance = 1e-10)
  }
  expect_error(GEL(x, type = "EuL", chull.fail = "wald"), "Euclidean")
  expect_error(GEL(x, type = "CR", gamma = 1, chull.fail = "adjusted"), "Euclidean")
  expect_error(GEL(x, type = "CR", gamma = 1, chull.fail = "taylor"), "Euclidean")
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
})


test_that("GEL validates scalar observations on the retained count support", {
  fit <- GEL(c(-2, NA, 1, 3), ct = c(1, 0, 2, 1), chull.fail = "adjusted", return.weights = TRUE)
  subset <- GEL(c(-2, 1, 3), ct = c(1, 2, 1), chull.fail = "adjusted", return.weights = TRUE)
  expect_equal(fit$logelr, subset$logelr)
  expect_equal(fit$wts, append(subset$wts, 0, after = 1L))
  expect_error(GEL(c(-2, NA, 1, 3)), "Non-finite observations")
})
