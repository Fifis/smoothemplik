cr_test_score <- function(p, ct, gamma) {
  # Evaluate the primal directly, choosing the representation centred at the nearer KL limit.
  w <- ct / sum(ct)
  log.r <- log(p / w)
  if (abs(gamma + 1) < abs(gamma)) {
    discrepancy <- sum(w * expm1((gamma + 1) * log.r)) / (gamma * (gamma + 1))
  } else {
    discrepancy <- sum(p * expm1(gamma * log.r)) / (gamma * (gamma + 1))
  }
  -sum(ct) * discrepancy
}


test_that("CR matches the analytical two-point fit through both KL limits", {
  z <- c(-1, 2)
  mu <- 0.2
  ct <- c(2, 3)
  w <- ct / sum(ct)
  p <- c(z[2] - mu, mu - z[1]) / diff(z)
  r <- p / w
  dp <- c(1, -1) / diff(z)  # The ray from the weighted mean towards mu points left.

  powers <- c(-2.2, -1 - 1e-10, -1 + 1e-10, -0.7, -1e-10, 1e-10, 0.6, 2.4)
  cases <- lapply(powers, function(gamma) {
    # The primal constraints determine p. Its derivative and Hessian give the score derivatives.
    h.first <- expm1(gamma * log(r)) / gamma
    h.second <- r^(gamma - 1)
    B <- sum(p * r^gamma)
    lambda <- diff(h.first) / (B * diff(z))
    fit <- CR(z, mu = mu, ct = ct, gamma = gamma, return.weights = TRUE, deriv = TRUE)
    expected <- list(wts = p, lam = lambda, logelr = cr_test_score(p, ct, gamma))
    expected.deriv <- -sum(ct) * c(sum(h.first * dp), sum(h.second * dp^2 / w))
    list(exitcode = fit$exitcode, fit = fit[names(expected)], expected = expected,
         deriv = fit$deriv, expected.deriv = expected.deriv)
  })
  expect_identical(vapply(cases, `[[`, 0L, "exitcode"), rep(0L, length(powers)))
  expect_equal(lapply(cases, `[[`, "fit"), lapply(cases, `[[`, "expected"), tolerance = 1e-9)
  expect_equal(lapply(cases, `[[`, "deriv"), lapply(cases, `[[`, "expected.deriv"), tolerance = 1e-8)
})


test_that("CR agrees with a three-point primal fit and handles zero masses", {
  ct <- c(3, 3, 4)
  mu <- 0.2
  gamma <- 0.6

  # The first two constraints determine the other masses as functions of the third.
  primal.p <- function(t) c(2 * t - mu, 1 + mu - 3 * t, t)
  primal.deriv <- function(t) {
    log.r <- log(primal.p(t) * sum(ct) / ct)
    sum(c(2, -3, 1) * expm1(gamma * log.r)) / gamma
  }
  p <- primal.p(uniroot(primal.deriv, c(mu / 2 + 1e-10, (1 + mu) / 3 - 1e-10), tol = 1e-14)$root)
  z <- setNames(c(-1, 0, 2, 99), letters[1:4])
  fit <- CR(z, mu = mu, ct = c(ct, 0), gamma = gamma, return.weights = TRUE)
  expect_equal(c(fit[c("exitcode", "wts", "logelr")], list(achieved.mean = sum(fit$wts * z))),
               list(exitcode = 0L, wts = setNames(c(p, 0), names(z)), logelr = cr_test_score(p, ct, gamma),
                    achieved.mean = mu), tolerance = 1e-9)

  # At gamma > 0 the derivative into the feasible simplex can be positive at p[3] = 0.
  z <- c(-1, 1, 10)
  ct <- c(1, 3, 6)
  p <- c(0.5, 0.5, 0)
  clipped <- lapply(c(0.5, 2), function(gamma) {
    h.first <- ((p * sum(ct) / ct)^gamma - 1) / gamma
    fit <- CR(z, ct = ct, gamma = gamma, return.weights = TRUE)
    expected <- list(exitcode = 0L, wts = p, logelr = cr_test_score(p, ct, gamma))
    list(fit = fit[names(expected)], expected = expected, boundary.deriv = sum(c(4.5, -5.5, 1) * h.first))
  })
  expect_true(all(vapply(clipped, `[[`, 0, "boundary.deriv") > 0))
  expect_equal(lapply(clipped, `[[`, "fit"), lapply(clipped, `[[`, "expected"), tolerance = 1e-9)

  # On a coordinate hull face, feasibility confines every fitted mass to the face.
  gamma <- 0.6
  fit <- CR(c(0, 1, 2), gamma = gamma, return.weights = TRUE)
  expect_identical(c(vapply(clipped, function(x) x$fit$wts[3], 0), fit$wts[2:3]), rep(0, 4))
  expect_equal(c(fit[c("exitcode", "wts", "logelr")], list(clipped = all(1 + gamma * fit$lam * c(1, 2) <= 0))),
               list(exitcode = 0L, wts = c(1, 0, 0), logelr = cr_test_score(c(1, 0, 0), rep(1, 3), gamma),
                    clipped = TRUE), tolerance = 1e-9)

  # A ray crossing an oblique hull face has no two-sided derivative.
  z <- rbind(c(0, -1), c(0, 1), c(1, -1), c(1, 1))
  rotation <- matrix(c(1, -1, 1, 1), 2)
  fit <- CR(z %*% rotation, mu = drop(c(0, 0.2) %*% rotation), gamma = gamma,
            return.weights = TRUE, deriv = TRUE)
  expect_equal(fit[c("exitcode", "wts", "deriv")],
               list(exitcode = 0L, wts = c(0.4, 0.6, 0, 0), deriv = rep(NA_real_, 2)), tolerance = 1e-9)
})


test_that("CR and HD certify fits close to the hull boundary", {
  # The optimiser stops on S times the moment residual, and S is small near the boundary. For
  # gamma = 2 the fit also lies by a clipping knot. The univariate dual gradient is monotone in the
  # multiplier, so bisection gives an independent reference.
  z <- c(-1.48, 1.58, -0.96, -0.92, -2, -0.27, -0.32, -0.63, -0.11, 0.43, -0.78, -1.29)
  reference <- function(zc, gamma) {
    tilt <- function(lambda) pmax(1 + gamma * lambda * zc, 0)^(1 / gamma)
    lower <- if (gamma < 0) -1 / (gamma * min(zc)) else -1e3
    upper <- if (gamma < 0) -1 / (gamma * max(zc)) else 1e3
    repeat {
      middle <- (lower + upper) / 2
      if (middle <= lower || middle >= upper) break
      if (sum(tilt(middle) * zc) > 0) upper <- middle else lower <- middle
    }
    tilt(lower) / sum(tilt(lower))
  }
  cases <- list(c(gamma = -0.5, gap = 10^-2.875), c(gamma = 0.5, gap = 1e-3), c(gamma = 2, gap = 10^-4.25))
  fits <- lapply(cases, function(x) {
    mu <- max(z) - x[["gap"]]
    fit <- CR(z, mu = mu, gamma = x[["gamma"]])
    list(exitcode = fit$exitcode, logelr = fit$logelr)
  })
  expected <- lapply(cases, function(x) {
    mu <- max(z) - x[["gap"]]
    list(exitcode = 0L, logelr = cr_test_score(reference(z - mu, x[["gamma"]]), rep(1, length(z)), x[["gamma"]]))
  })
  expect_equal(fits, expected, tolerance = 1e-9)
})


test_that("CR delegates the special powers to the established estimators", {
  z <- c(-1, 1, 10)
  ct <- c(1, 3, 6)
  hd <- HD(z, ct = ct, return.weights = TRUE)
  expect_equal(list(default = CR(z, ct = ct, return.weights = TRUE),
                    EL1 = CR(z, ct = ct, gamma = -1, type = "EL1", newton.control = list(itermax = 80), return.weights = TRUE),
                    HD = CR(z, ct = ct, gamma = -0.5, return.weights = TRUE),
                    ET = CR(z, ct = ct, gamma = 0, return.weights = TRUE)),
               list(default = EL(z, ct = ct, return.weights = TRUE),
                    EL1 = EL(z, ct = ct, type = "EL1", newton.control = list(itermax = 80), return.weights = TRUE),
                    HD = hd, ET = ET(z, ct = ct, return.weights = TRUE)))

  # The quadratic delegation retains signed probabilities and honours explicit variance weights.
  quadratic <- CR(z, ct = ct, gamma = 1, return.weights = TRUE)
  expect_equal(list(default = quadratic, signed = unname(quadratic$wts[3] < 0),
                    explicit = CR(z, ct = ct, gamma = 1, vt = NULL, return.weights = TRUE)),
               list(default = EuL(z, ct = ct, vt = ct, return.weights = TRUE), signed = TRUE,
                    explicit = EuL(z, ct = ct, return.weights = TRUE)))

  routed <- GEL(z, ct = ct, type = "CR", gamma = 1, return.weights = TRUE)
  expect_equal(routed[c("logelr", "wts", "lam")], quadratic[c("logelr", "wts", "lam")])

  # CR takes all the arguments of EL1 and selects quartic EL within gamma = -1.
  X <- cbind(c(-1.2, 0.4, 2.1, -0.3, 1.7, 0.9, -2, 0.1), c(0.5, 1.3, 0.2, 2.2, 0.8, 1.9, 0.4, 1.1))
  w <- c(2, 1, 3, 1, 2, 2, 1, 3)
  mu <- c(0.3, 1.2)
  el.args <- list(shift = 0.05, lambda.init = c(0.1, -0.1), deriv = TRUE, log.control = list(order = 4),
                  weight.control = list(renormalise = TRUE), newton.control = list(itermax = 50))
  expect_identical(do.call(CR, c(list(X, mu, w, gamma = -1, return.weights = TRUE), el.args)),
                   structure(do.call(EL1, c(list(X, mu, w, return.weights = TRUE), el.args)), method = "EL1"))
  expect_identical(CR(X, c(3, 0), w, gamma = -1, quartic = TRUE, lambda.init = c(0.1, 0), deriv = TRUE, return.weights = TRUE),
                   QEL(X, c(3, 0), w, lambda.init = c(0.1, 0), deriv = TRUE, return.weights = TRUE))
  # GEL routes the quartic case to QEL, including its convex-hull options.
  expect_identical(GEL(X, mu = c(3, 0), ct = w, type = "CR", gamma = -1, quartic = TRUE, chull.fail = "taylor"),
                   GEL(X, mu = c(3, 0), ct = w, type = "QEL", chull.fail = "taylor"))
  expect_error(GEL(X, mu = c(3, 0), ct = w, type = "CR", gamma = -1, quartic = TRUE, chull.fail = "extended"), "unavailable for quartic")

  # An explicit FALSE is the ordinary CR family, including both limiting and closed-form cases.
  powers <- c(-1, -0.5, 0, 0.6, 1)
  expect_identical(lapply(powers, function(g) GEL(z, type = "CR", gamma = g, quartic = FALSE)),
                   lapply(powers, function(g) GEL(z, type = "CR", gamma = g)))
  expect_error(GEL(z, type = "EL0", upper = Inf, newton.control = list(itermax = 1L)), "only verbose")

  # The family dispatcher preserves the selected method alongside the backend result.
  global <- CR(z, ct = ct, gamma = 0.6, return.weights = TRUE)
  routed.hd <- GEL(z, ct = ct, type = "HD", return.weights = TRUE)
  routed.cr <- GEL(z, ct = ct, type = "CR", gamma = 0.6, return.weights = TRUE)
  expect_equal(list(HD = routed.hd[names(hd)], CR = routed.cr[names(global)],
                    methods = c(attr(routed.hd, "method"), attr(routed.cr, "method"))),
               list(HD = hd, CR = global, methods = c("HD", "CR")))
})


test_that("GEL applies the adjustment before routing a CR fit", {
  z <- c(-1, 1, 10)
  ct <- c(1, 3, 6)
  direct <- GEL(z, ct = ct, chull.fail = "adjusted", return.weights = TRUE)
  special <- GEL(z, ct = ct, type = "CR", gamma = -1, chull.fail = "adjusted", return.weights = TRUE)
  expect_equal(list(fit = special[names(direct)], point = attr(special, "point1"), method = attr(special, "method")),
               list(fit = direct[names(direct)], point = attr(direct, "point1"), method = "CR"))
  expect_error(CR(z, ct = ct, gamma = 0.6, chull.fail = "adjusted"), "Unused CR arguments")

  # The extra observation enters the fit even when the original target lies outside the hull.
  mu <- 12
  point <- mu - max(1, log(sum(ct)) / 2) * (sum(ct * z) / sum(ct) - mu)
  manual <- CR(c(z, point), mu = mu, ct = c(ct, 1), gamma = 0.6, return.weights = TRUE)
  routed <- GEL(z, mu = mu, ct = ct, type = "CR", gamma = 0.6, chull.fail = "adjusted", return.weights = TRUE)
  expect_equal(list(fit = routed[names(manual)], point = attr(routed, "point1"), total = attr(routed, "total.count")),
               list(fit = manual, point = point, total = sum(ct) + 1))
})


test_that("conditional CR profiles compact multivariate moment rows", {
  z <- rbind(c(-2, -2), c(2, -2), c(2, 2), c(-2, 2), c(0, 0))
  mu <- c(0.45, 0.2)
  offset <- 0.2
  gamma <- 0.6
  rho <- function(theta, data, offset) sweep(data, 2, theta, "-") + offset
  w <- rbind(c(6, 2, 4, 3, 0), c(7, 3, 3, 5, 1), c(6, 1, 4, 2, 0),
             c(5, 4, 3, 3, 1), c(4, 6, 1, 3, 0))

  # Test the compact format with zero-weight rows omitted from the corresponding subsets.
  compact <- lapply(seq_len(nrow(w)), function(i) {
    idx <- which(w[i, ] > 0)
    list(idx = idx, ct = w[i, idx])
  })
  g <- rho(mu, z, offset)
  fits <- lapply(compact, function(row) {
    CR(g[row$idx, , drop = FALSE], ct = row$ct, gamma = gamma, return.weights = TRUE,
       weight.control = list(renormalise = TRUE))
  })
  args <- list(rho = rho, theta = mu, data = z, type = "CR", gamma = gamma,
               sel.weights = compact, offset = offset,
               attach.attributes = c("ELRs", "exitcode", "probabilities"))
  fit <- do.call(SGEL, args)
  exact.rows <- vapply(fits, `[[`, 0, "logelr")
  expect_equal(list(total = as.numeric(fit), rows = attr(fit, "ELRs"), probabilities = attr(fit, "probabilities"),
                    exitcode = attr(fit, "exitcode")),
               list(total = sum(exact.rows), rows = exact.rows, probabilities = lapply(fits, `[[`, "wts"),
                    exitcode = rep(0L, nrow(w))))
  dense.args <- args
  dense.args$sel.weights <- w
  expect_equal(attr(do.call(SGEL, dense.args), "ELRs"), exact.rows)

  # Smith's local GEL criterion uses the centred dual objective evaluated in each row.
  manual.gel <- vapply(seq_along(compact), function(i) {
    row <- compact[[i]]
    s <- drop(g[row$idx, , drop = FALSE] %*% fits[[i]]$lam)
    sum(row$ct * expm1((1 + gamma) * log1p(gamma * s) / gamma)) / (1 + gamma)
  }, 0)
  args$criterion <- "gel"
  args$weight.control <- list(renormalise = FALSE, tolerance = 0, truncate.to = 0)
  gel <- do.call(SGEL, args)
  expect_equal(list(rows = attr(gel, "ELRs"), total = as.numeric(gel), probabilities = attr(gel, "probabilities")),
               list(rows = manual.gel, total = sum(manual.gel), probabilities = attr(fit, "probabilities")),
               tolerance = 1e-9)

  # EL has coincident criteria. For ET the centred dual is expm1 of the per-unit log score.
  limits <- lapply(c(-1, 0), function(power) {
    args$gamma <- power
    args$criterion <- "discrepancy"
    local.d <- attr(do.call(SGEL, args), "ELRs")
    args$criterion <- "gel"
    local.g <- attr(do.call(SGEL, args), "ELRs")
    totals <- rowSums(w)
    list(observed = local.g, expected = if (power == -1) local.d else totals * expm1(local.d / totals))
  })
  expect_equal(lapply(limits, `[[`, "observed"), lapply(limits, `[[`, "expected"), tolerance = 1e-9)
})


test_that("SGEL forwards model-specific gamma and criterion arguments", {
  z <- c(-2, -1, 1, 2)
  w <- matrix(0.25, 4L, 4L)
  rho <- function(theta, data, gamma = 0.25, criterion = "shift") {
    stopifnot(identical(criterion, "shift"))
    data - theta + gamma
  }
  reference <- SGEL(function(theta, data) data - theta + 0.25, theta = 0.4, data = z, sel.weights = w, type = "EL0")
  forwarded <- list(SGEL(rho, theta = 0.4, data = z, sel.weights = w, type = "EL0", gamma = 0.25, criterion = "shift"),
                    SGEL(rho, theta = 0.4, data = z, sel.weights = w, type = "EL0", gamma = 0.25),
                    SGEL(rho, theta = 0.4, data = z, sel.weights = w, type = "EL0", criterion = "shift"))
  expect_equal(forwarded, rep(list(reference), 3))
})

test_that("An explicit newton.control$verbose takes precedence over verbose in every estimator", {
  z <- c(-1.5, -0.4, 0.3, 1.1, 2.4, 0.9)
  expect_output(CR(z, 0.2, gamma = -1, verbose = TRUE), "brentZero")
  expect_output(CR(cbind(z, z^2), c(0.2, 1.5), gamma = -1, verbose = TRUE), "Iter 1")
  expect_output(CR(z, 0.2, gamma = 0.6, verbose = TRUE), "Iter 1")
  expect_silent(CR(z, 0.2, gamma = 0.6, verbose = TRUE, newton.control = list(verbose = FALSE)))
  # The unbounded Brent and Euclidean fits follow the same rule.
  expect_output(EL0(z, 0.2, newton.control = list(verbose = TRUE)), "brentZero")
  expect_silent(EL0(z, 0.2, verbose = TRUE, newton.control = list(verbose = FALSE)))
  expect_warning(EuL(z, 0.2, ct = c(1, 2, 1e-12, 3, 1, 2), newton.control = list(verbose = TRUE)), "closer to 0")
  # A bounded scalar EL fit also reports its processed weights.
  expect_warning(capture.output(CR(z, 0.2, ct = c(1, 2, 1e-12, 3, 1, 2), gamma = -1, verbose = TRUE, lower = 0.6)),
                 "Positive counts closer to 0")
})

test_that("Standalone CR validates its power, moment data, counts, and extra controls", {
  z <- c(-2, -1, 1, 3)
  expect_error(CR(z, gamma = "HD"), "finite numeric scalar")
  expect_error(CR(z, mu = c(0, 1), gamma = 0.6), "length of mu")
  expect_error(CR(z, ct = c(1, 2), gamma = 0.6), "length of ct")
  expect_error(CR(z, gamma = 0.6, extra = TRUE), "Unused CR arguments")
  expect_error(CR(z, gamma = 1, vt = rep(1, 4), vt = 1:4), "Duplicated extra arguments")
  expect_error(CR(z, gamma = 0.6, lambda.init = 1:2), "length of lambda.init")

  # Only EL has a shifted or Taylor-extended logarithm, and its quartic variant needs gamma = -1.
  expect_error(CR(z, gamma = 0.6, quartic = TRUE), "requires gamma = -1")
  expect_error(CR(z, gamma = 0.6, shift = 0.1), "requires gamma = -1")
  expect_error(CR(z, gamma = -1, quartic = TRUE, log.control = list(order = 4)), "log.control requires")
  expect_error(CR(z, gamma = 1, deriv = TRUE), "does not use")

  # Negative powers need positive masses, so a target on a face is infeasible.
  corners <- rbind(c(0, 0), c(2, 0), c(0, 2))
  expect_warning(CR(corners, mu = c(0, 0.5), gamma = -0.7, newton.control = list(verbose = TRUE)), "on a boundary")
  expect_warning(CR(corners, mu = c(3, 0.5), gamma = 0.6, newton.control = list(verbose = TRUE)), "coordinate bounds")
})

