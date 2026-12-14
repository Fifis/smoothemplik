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

  for (gamma in c(-2.2, -1 - 1e-10, -1 + 1e-10, -0.7, -1e-10, 1e-10, 0.6, 2.4)) {
    # The primal constraints determine p. Its derivative and Hessian give the score derivatives.
    h.first <- expm1(gamma * log(r)) / gamma
    h.second <- r^(gamma - 1)
    B <- sum(p * r^gamma)
    lambda <- diff(h.first) / (B * diff(z))
    expected.deriv <- -sum(ct) * c(sum(h.first * dp), sum(h.second * dp^2 / w))

    fit <- CR(z, mu = mu, ct = ct, gamma = gamma, return.weights = TRUE, deriv = TRUE)
    expect_identical(fit$exitcode, 0L)
    expect_equal(fit$wts, p, tolerance = 1e-9)
    expect_equal(fit$lam, lambda, tolerance = 1e-9)
    expect_equal(fit$logelr, cr_test_score(p, ct, gamma), tolerance = 1e-9)
    expect_equal(fit$deriv, expected.deriv, tolerance = 1e-8)
  }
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
  expect_identical(fit$exitcode, 0L)
  expect_equal(fit$wts, setNames(c(p, 0), names(z)), tolerance = 1e-9)
  expect_equal(sum(fit$wts * z), mu, tolerance = 1e-9)
  expect_equal(fit$logelr, cr_test_score(p, ct, gamma), tolerance = 1e-9)

  # At gamma > 0 the derivative into the feasible simplex can be positive at p[3] = 0.
  z <- c(-1, 1, 10)
  ct <- c(1, 3, 6)
  p <- c(0.5, 0.5, 0)
  for (gamma in c(0.5, 2)) {
    h.first <- ((p * sum(ct) / ct)^gamma - 1) / gamma
    expect_gt(sum(c(4.5, -5.5, 1) * h.first), 0)
    fit <- CR(z, ct = ct, gamma = gamma, return.weights = TRUE)
    expect_identical(fit$exitcode, 0L)
    expect_equal(fit$wts, p, tolerance = 1e-9)
    expect_equal(fit$wts[3], 0, tolerance = 0)
    expect_equal(fit$logelr, cr_test_score(p, ct, gamma), tolerance = 1e-9)
  }

  # On a coordinate hull face, feasibility confines every fitted mass to the face.
  gamma <- 0.6
  fit <- CR(c(0, 1, 2), gamma = gamma, return.weights = TRUE)
  expect_identical(fit$exitcode, 0L)
  expect_equal(fit$wts, c(1, 0, 0), tolerance = 0)
  expect_lte(max(1 + gamma * fit$lam * c(1, 2)), 0)
  expect_equal(fit$logelr, cr_test_score(c(1, 0, 0), rep(1, 3), gamma), tolerance = 1e-9)

  # A ray crossing an oblique hull face has no two-sided derivative.
  z <- rbind(c(0, -1), c(0, 1), c(1, -1), c(1, 1))
  rotation <- matrix(c(1, -1, 1, 1), 2)
  fit <- CR(z %*% rotation, mu = drop(c(0, 0.2) %*% rotation), gamma = gamma,
            return.weights = TRUE, deriv = TRUE)
  expect_identical(fit$exitcode, 0L)
  expect_equal(fit$wts, c(0.4, 0.6, 0, 0), tolerance = 1e-9)
  expect_equal(fit$deriv, rep(NA_real_, 2))
})


test_that("CR delegates the special powers to the established estimators", {
  z <- c(-1, 1, 10)
  ct <- c(1, 3, 6)
  expect_equal(CR(z, ct = ct, return.weights = TRUE),
               EL(z, ct = ct, return.weights = TRUE))
  expect_equal(CR(z, ct = ct, gamma = -1, type = "EL1", itermax = 80, return.weights = TRUE),
               EL(z, ct = ct, type = "EL1", itermax = 80, return.weights = TRUE))
  expect_equal(CR(z, ct = ct, gamma = -0.5, return.weights = TRUE),
               HD(z, ct = ct, return.weights = TRUE))
  expect_equal(CR(z, ct = ct, gamma = 0, return.weights = TRUE),
               ET(z, ct = ct, return.weights = TRUE))
  direct.hd <- HD(z, ct = ct, return.weights = TRUE)
  routed.hd <- EL(z, ct = ct, type = "HD", return.weights = TRUE)
  expect_equal(routed.hd[names(direct.hd)], direct.hd)
  expect_identical(attr(routed.hd, "method"), "HD")
  direct.adjusted <- EL(z, ct = ct, chull.fail = "adjusted")
  routed.adjusted <- EL(z, ct = ct, type = "CR", gamma = -1, chull.fail = "adjusted")
  expect_equal(routed.adjusted[names(direct.adjusted)], direct.adjusted[names(direct.adjusted)])
  expect_equal(attr(routed.adjusted, "point1"), attr(direct.adjusted, "point1"))

  # The quadratic delegation retains signed probabilities and honours explicit variance weights.
  quadratic <- CR(z, ct = ct, gamma = 1, return.weights = TRUE)
  expect_equal(quadratic, EuL(z, ct = ct, vt = ct, return.weights = TRUE))
  expect_lt(quadratic$wts[3], 0)
  expect_equal(CR(z, ct = ct, gamma = 1, vt = NULL, return.weights = TRUE),
               EuL(z, ct = ct, return.weights = TRUE))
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
  fit <- do.call(smoothEmplik, args)
  expect_equal(attr(fit, "exitcode"), rep(0L, nrow(w)))
  expect_equal(attr(fit, "ELRs"), vapply(fits, function(x) x$logelr, 0))
  expect_equal(attr(fit, "probabilities"), lapply(fits, function(x) x$wts))
  expect_equal(do.call(SEL, args), fit)

  # Smith's local GEL criterion uses the centred dual objective evaluated in each row.
  manual.gel <- vapply(seq_along(compact), function(i) {
    row <- compact[[i]]
    s <- drop(g[row$idx, , drop = FALSE] %*% fits[[i]]$lam)
    sum(row$ct * expm1((1 + gamma) * log1p(gamma * s) / gamma)) / (1 + gamma)
  }, 0)
  args$criterion <- "gel"
  args$weight.control <- list(renormalise = FALSE, tolerance = 0, truncate.to = 0)
  gel <- do.call(smoothEmplik, args)
  expect_equal(attr(gel, "ELRs"), manual.gel, tolerance = 1e-9)
  expect_equal(as.numeric(gel), sum(manual.gel), tolerance = 1e-9)
  expect_equal(attr(gel, "probabilities"), attr(fit, "probabilities"), tolerance = 1e-9)

  # EL has coincident criteria. For ET the centred dual is expm1 of the per-unit log score.
  for (power in c(-1, 0)) {
    args$gamma <- power
    args$criterion <- "discrepancy"
    local.d <- attr(do.call(smoothEmplik, args), "ELRs")
    args$criterion <- "gel"
    local.g <- attr(do.call(smoothEmplik, args), "ELRs")
    totals <- rowSums(w)
    expect_equal(local.g, if (power == -1) local.d else totals * expm1(local.d / totals),
                 tolerance = 1e-9)
  }

  global <- CR(g, ct = w[2, ], gamma = gamma, return.weights = TRUE)
  routed <- EL(g, ct = w[2, ], type = "CR", gamma = gamma, return.weights = TRUE)
  expect_equal(routed[names(global)], global)
  expect_identical(attr(routed, "method"), "CR")
})


test_that("legacy smoothed likelihood forwards model-specific gamma and criterion arguments", {
  z <- c(-2, -1, 1, 2)
  w <- matrix(0.25, 4L, 4L)
  rho <- function(theta, data, gamma, criterion) {
    stopifnot(identical(criterion, "shift"))
    data - theta + gamma
  }
  reference <- function(theta, data) data - theta + 0.25
  expect_equal(smoothEmplik(rho, theta = 0.4, data = z, sel.weights = w, type = "EL0",
                            gamma = 0.25, criterion = "shift"),
               smoothEmplik(reference, theta = 0.4, data = z, sel.weights = w, type = "EL0"))
})
