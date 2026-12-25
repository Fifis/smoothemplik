test_that("with flat weights the smoothed GEL of a location model is the unconditional GEL", {
  y <- c(-1.2, 0.3, 2.1, -0.4, 1.5, 0.8, -2, 0.1)
  rho <- function(theta, data) data - theta
  types <- c("EL0", "ET", "HD", "EuL")
  smoothed <- sapply(types, function(type) {
    -SGEL(rho, 0.2, y, sel.weights = matrix(1 / 8, 8, 8), type = type, minus = TRUE, weight.control = NULL)
  })
  expect_equal(smoothed, sapply(types, function(type) GEL(y, mu = 0.2, type = type)$logelr))
  # Non-finite moments give the bad value.
  expect_identical(c(SGEL(rho, NA, y), SGEL(rho, NA, y, minus = TRUE)), c(-Inf, Inf))
})

test_that("the compiled local fits reproduce GEL row by row in every weight format", {
  set.seed(7)
  n <- 8
  x <- sort(runif(n))
  y <- cbind(rnorm(n) + x, rexp(n) - 1)
  rownames(y) <- letters[1:n]
  w <- kernelWeights(x, bw = 0.6, kernel = "epanechnikov")
  w[1, ] <- c(2, 3, rep(0, n - 2))  # Two observations cannot surround the target.
  rho <- function(theta, data) sweep(y, 2, theta)
  smooth <- function(weights = w, ...) SGEL(rho, c(0, 0.1), sel.weights = weights, attach.attributes = "all", ...)
  for (type in c("EL", "QEL")) {
    fits <- lapply(1:n, function(i) GEL(rho(c(0, 0.1)), ct = w[i, ], type = type, return.weights = TRUE,
                                        weight.control = list(renormalise = TRUE)))
    pick <- function(field) unlist(lapply(fits, "[[", field))
    expect_equal(attributes(smooth(type = type))[c("ELRs", "lam", "nabla", "exitcode", "probabilities")],
                 list(ELRs = pick("logelr"), lam = pick("lam"), nabla = pick("gradnorm"), exitcode = pick("exitcode"),
                      probabilities = lapply(fits, "[[", "wts")))
  }

  # Rounding leaves tiny weights at the window edges, which the compact
  # rows omit, and the scale of the weights is irrelevant.
  chunk <- function(i, data) if (length(i) > 1) sparseMatrixToList(w[i, ]) else sparseVectorToList(w[i, ])
  capture.output(single <- smooth(chunk, chunks = n, verbose = TRUE))
  reference <- smooth()
  expect_equal(list(smooth(sparse = TRUE), smooth(split(2^-40 * w, row(w))),
                    smooth(function(i, data) w[i, ], chunks = 3),
                    as.numeric(single), as.numeric(smooth(chunk, chunks = 3))),
               c(rep(list(reference), 3), rep(list(as.numeric(reference)), 2)))
  expect_error(smooth(function(i, data) w[-1, ]), "incompatible dimensions")
  expect_error(smooth(rep(list(list(idx = 1:2, ct = 1)), n)), "length of ct")
})

test_that("compact rows follow the R rules of subscripting, also when tracing keeps the fits in R", {
  z <- c(a = -2, b = -1, c = 1, d = 3)
  rows <- list(list(idx = c(TRUE, FALSE, TRUE, TRUE), ct = c(2, 1e-10, 4)), list(idx = -2, ct = 1:3),
               list(idx = c("b", "c"), ct = 1:2), list(idx = c(1, 1, 3), ct = c(1, 2, 4)))
  smooth <- function(trace, renormalise = TRUE) {
    SGEL(function(theta, data) data - theta, 0, z, sel.weights = rows, type = "ET", attach.attributes = "all",
         weight.control = list(renormalise = renormalise, tolerance = 1e-8, truncate.to = 0.01),
         newton.control = list(verbose = trace))
  }
  capture.output(traced <- suppressWarnings(smooth(TRUE)))
  expect_identical(list(smooth(FALSE), smooth(FALSE, renormalise = 1)), list(traced, traced))
})

test_that("SGEL evaluates the discrepancy or the centred GEL dual, and continues both beyond the hull", {
  z <- c(-2, 0, 3)
  w <- rbind(c(2, 3, 2), c(3, 2, 1), c(1, 2, 2))
  smooth <- function(mu, ...) {
    attributes(SGEL(function(theta, data, offset) data - theta + offset, mu + 1, z, sel.weights = w, type = "CR",
                    offset = 1, weight.control = list(renormalise = FALSE), attach.attributes = TRUE, ...))
  }
  dual <- function(...) smooth(..., criterion = "gel")$ELRs
  fit <- smooth(0.7, gamma = 0.6)
  loss <- ((1 + 0.6 * outer(c(fit$lam), z - 0.7))^(1.6 / 0.6) - 1) / 1.6
  expect_equal(list(fit$ELRs, dual(0.7, gamma = 0.6)),
               list(apply(w, 1, function(ct) GEL(z, ct, 0.7, type = "CR", gamma = 0.6)$logelr), rowSums(w * loss)),
               ignore_attr = TRUE)
  # The two criteria coincide for EL. The transformation has finite limits.
  expect_equal(c(dual(0.7, gamma = -1), crLocalGELScore(0, 0.6, 5), crLocalGELScore(-5, 0, 5),
                 crLocalGELScore(-1e308, 2.4, 1), crLocalGELScore(-1e-320, 1e-10, 1)),
               c(smooth(0.7, gamma = -1)$ELRs, 0, 5 * expm1(-1), -1 / 3.4, -1e-320))

  # Each row continues its own fit from the same splices, which SGEL measures from the target.
  rows <- function(method) {
    apply(w, 1, function(ct) as.numeric(method(z, 3.1, 0.6, ct = ct, exgel.control = list(xlim = c(-1.7, 2.4)))))
  }
  moved <- list(xlim = c(-1.7, 2.4) - 3.1)
  expect_equal(list(smooth(3.1, gamma = 0.6, chull.fail = "taylor", exgel.control = moved)$ELRs,
                    smooth(3.1, gamma = 0.6, chull.fail = "wald", exgel.control = moved)$ELRs),
               list(rows(ExGEL1), rows(ExGEL2)))
  # The other criterion is continued by its own Taylor polynomial, here from 1.5 to 3.5, or by the Wald statistic.
  taylor <- function(gamma) {
    near <- sapply(1.5 + c(-1e-3, 0, 1e-3), dual, gamma = gamma)
    drop(near[, 2] + near %*% c(-1, 0, 1) / 1e-3 + near %*% c(2, -4, 2) / 1e-6)
  }
  beyond <- list(xlim = c(-1.7, 1.5) - 3.5)
  means <- drop(w %*% z) / rowSums(w)
  wald <- -rowSums(w) * (40 - means)^2 / (drop(w %*% z^2) / rowSums(w) - means^2) / 2
  expect_equal(list(dual(3.5, gamma = -0.5, chull.fail = "taylor", exgel.control = beyond),
                    dual(3.5, gamma = 0, chull.fail = "taylor", exgel.control = beyond),
                    dual(40, gamma = -0.5, chull.fail = "wald", exgel.control = list(fmax = 2))),
               list(taylor(-0.5), taylor(0), wald), tolerance = 1e-4)
})

test_that("the moment function receives gamma and criterion unless the CR fit needs them", {
  z <- c(-2, -1, 1, 2)
  rho <- function(theta, data, gamma = 0, criterion = "a") data - theta + gamma + (criterion == "b") / 2
  smooth <- function(theta = 0.4, ...) SGEL(rho, theta, z, sel.weights = matrix(1, 4, 4), type = "EL0", ...)
  expect_equal(c(smooth(gamma = 0.25), smooth(criterion = "b"), smooth(gamma = 0.25, criterion = "b")),
               c(smooth(0.15), smooth(-0.1), smooth(-0.35)))
})

test_that("SGEL reports the failed local fits together, and force keeps them in the sum", {
  # The third observation has no neighbours, so its criterion cannot be continued.
  y <- c(-2, 3, 0)
  w <- rbind(c(1, 1, 1), c(1, 1, 1), c(0, 0, 1))
  smooth <- function(...) SGEL(function(theta, data) data - theta, 0, y, sel.weights = w, type = "CR", gamma = 0.6,
                               criterion = "gel", chull.fail = "taylor", attach.attributes = "all", ...)
  reason <- "SGEL failed in 1 of 3 local fits. Rows [3], exit code 4: There must be at least two unique observations"
  expect_error(smooth(), reason, fixed = TRUE)
  expect_warning(forced <- smooth(force = TRUE), reason, fixed = TRUE)
  score <- crLocalGELScore(GEL(y, type = "CR", gamma = 0.6)$logelr / 3, 0.6, total = 1)
  expect_equal(attributes(forced)[c("ELRs", "exitcode")], list(ELRs = c(score, score, 0), exitcode = c(NA, NA, 4L)))
  # The squares of the third row overflow.
  expect_error(SGEL(function(theta, data) data, 0, cbind(c(-2, -1, 3e200, 1), c(1, 3, -2e200, -3)),
                    sel.weights = matrix(1, 4, 4), type = "ET"),
               "SGEL failed in 4 of 4 local fits. Rows [1, 2, 3, 4], exit code 4: Could not compute the Newton step",
               fixed = TRUE)
})

test_that("forked processes give the same fits and pass on their errors", {
  skip_on_os("windows")
  z <- c(-2, -1, 1, 3)
  w <- matrix(1:16, 4)
  smooth <- function(...) SGEL(function(theta, data) data - theta, 0, z, attach.attributes = "all", cores = 2, ...)
  expect_identical(smooth(sel.weights = w),
                   SGEL(function(theta, data) data - theta, 0, z, attach.attributes = "all", sel.weights = w))
  suppressWarnings(expect_error(smooth(sel.weights = -w, chull.fail = "taylor"), "Negative weights"))
})
