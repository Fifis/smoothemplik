test_that("SGEL works for a simple linear model", {
  set.seed(1)
  x <- sort(rlnorm(50))
  # Heteroskedastic DGP
  y <- 1 + 1*x + rnorm(50) * (1 + x + sin(x))
  mod.OLS <- lm(y ~ x)
  rho <- function(theta, ...) y - theta[1] - theta[2]*x  # Moment function
  w <- kernelWeights(x, PIT = TRUE, bw = 0.25, kernel = "epanechnikov")
  w <- w / rowSums(w)
  objective <- function(b) SGEL(rho = rho, theta = b, sel.weights = w)
  expect_type(objective(coef(mod.OLS)), "double")
  gradient <- function(b) c(objective(b + c(1e-5, 0)) - objective(b - c(1e-5, 0)),
                           objective(b + c(0, 1e-5)) - objective(b - c(0, 1e-5)))/2e-5
  fit <- optim(coef(mod.OLS), objective, gr = gradient, method = "BFGS", control = list(fnscale = -1, reltol = 1e-6))
  expect_equal(fit$convergence, 0)
  expect_lt(fit$value, 0)

  diagnostics <- SGEL(rho = rho, theta = fit$par, sel.weights = w, type = "EL0", attach.attributes = "all")
  a <- attributes(diagnostics)
  expect_equal(names(a), c("ELRs", "residuals", "lam", "nabla", "exitcode", "probabilities"))
  r <- rho(fit$par)
  expect_equal(a$residuals, r)
  expect_equal(a$exitcode, rep(0, 50))
  expect_lt(max(abs(sapply(1:50, function(i) sum(w[i, ]*r / (1 + a$lam[i]*r))))), 1e-14)

  # Testing alternative calls
  diagnostics.logical <- SGEL(rho = rho, theta = fit$par, sel.weights = w, type = "EL0", attach.attributes = TRUE)
  expect_identical(diagnostics, diagnostics.logical)
})

test_that("SGEL handles bad inputs", {
  set.seed(1)
  x <- sort(rlnorm(50))
  # Heteroskedastic DGP
  y <- 1 + 1*x + rnorm(50) * (1 + x + sin(x))
  mod.OLS <- lm(y ~ x)
  rho <- function(theta, ...) x*NA  # Bad moment function
  w <- kernelWeights(x, PIT = TRUE, bw = 0.25, kernel = "epanechnikov")
  w <- w / rowSums(w)
  objective <- function(b) SGEL(rho = rho, theta = b, sel.weights = w)
  expect_identical(objective(c(1, 1)), -Inf)

  rho <- function(theta, ...) y - theta[1] - theta[2]*x  # Restoring the moment function
  w <- w[-1, ]  # Non-square weight matrix
  expect_error(objective(c(1, 1)), "matrix with incompatible dimensions")

  # Ruining the weight function
  wfun <- function(ii, data) return("Failure")
  expect_error(SGEL(rho, theta = c(1, 1), data = d, sel.weights = wfun),
               "returned an unsupported type")
})

test_that("Chunking of weight matrices works", {
  set.seed(1)
  x <- sort(rlnorm(50))
  y <- rlnorm(50) - 1
  w <- kernelWeights(pit(x), bw = 0.2, kernel = "epanechnikov")
  w <- w / rowSums(w)
  d <- data.frame(x = x, y = y)
  wfun <- function(ii, data) {
    px <- pit(data$x)
    k <- kernelWeights(x = px, xout = px[ii], bw = 0.2, kernel = "epanechnikov")
  }
  wlst <- sparseMatrixToList(w)
  rho <- function(theta, ...) y - theta  # For mean estimation

  a1 <- SGEL(rho, theta = 0, data = NULL, sel.weights = w, chunks = 1)
  # Weights as a function with chunks
  a2 <- SGEL(rho, theta = 0, data = d, sel.weights = wfun, chunks = 5)
  expect_identical(a1, a2)
  # Weights as a function with chunks and sparsification
  a3 <- SGEL(rho, theta = 0, data = d, sel.weights = wfun, chunks = 5, sparse = TRUE)
  expect_identical(a1, a3)
  # Weights in a list
  a4 <- SGEL(rho, theta = 0, data = d, sel.weights = wlst)
  expect_identical(a1, a4)


  expect_error(SGEL(rho, theta = 0, data = d, sel.weights = wfun, chunks = 1000),
               "'chunks' must be an integer")
  expect_error(SGEL(rho, theta = 0, data = d, sel.weights = w, chunks = 5),
               "must be a function returning")
  expect_error(SGEL(rho, theta = 0, data = d, sel.weights = "weights"),
               "must be a function, a list")
})

test_that("SGEL profiles weighted CR tails with Taylor and Wald controls", {
  z <- c(-2, -1, 0, 1, 3)
  rows <- rbind(c(2, 1, 3, 5, 2), c(3, 2, 1, 2, 1))
  w <- rows[c(1, 2, 1, 2, 1), , drop = FALSE]
  rho <- function(theta, data, offset) data - theta + offset
  mu <- 3.1
  offset <- 0.25
  limits <- c(-1.7, 2.4)
  methods <- list(taylor = ExGEL1, wald = ExGEL2)

  for (splice in names(methods)) {
    # Match the local count scaling, and put the same splices on the data and residual scales.
    renormalise <- splice == "wald"
    counts <- if (renormalise) w / rowSums(w) else w
    expected <- apply(counts, 1, function(ct) {
      as.numeric(methods[[splice]](z, mu, gamma = 0.6, ct = ct, exgel.control = list(xlim = limits)))
    })
    fit <- SGEL(rho, theta = mu + offset, data = z, type = "CR", gamma = 0.6,
               sel.weights = w, chull.fail = splice, exgel.control = list(xlim = limits - mu),
               offset = offset, weight.control = list(renormalise = renormalise, tolerance = 0),
               attach.attributes = "ELRs")
    expect_equal(list(total = as.numeric(fit), rows = attr(fit, "ELRs")),
                 list(total = sum(expected), rows = expected), tolerance = 1e-10)
  }
})

test_that("SGEL continues the local GEL score itself beyond the HD discrepancy range", {
  z <- c(-2, -1, 0, 1, 3)
  rows <- rbind(c(2, 1, 3, 5, 2), c(3, 2, 1, 2, 1))
  w <- rows[c(1, 2, 1, 2, 1), , drop = FALSE]
  rho <- function(theta, data) data - theta
  limits <- c(-1.7, 2.4)
  targets <- c(8, 10)

  # For HD, a fitted exact log score L has centred GEL score H(L) = L + L^2/(8N).
  # Differentiate at the known interior splice and continue that quadratic along the ray.
  expected <- t(apply(w, 1, function(ct) {
    at <- HD(z, mu = limits[2L], ct = ct, deriv = TRUE)
    N <- sum(ct)
    L <- at$logelr
    d <- targets - limits[2L]
    slope <- 1 + L / (4 * N)
    L + L^2 / (8 * N) + d * slope * at$deriv[1L] +
      d^2 / 2 * (slope * at$deriv[2L] + at$deriv[1L]^2 / (4 * N))
  }))
  evaluate <- function(mu, splice, criterion = "gel") {
    SGEL(rho, theta = mu, data = z, type = "CR", gamma = -0.5, sel.weights = w,
        chull.fail = splice, criterion = criterion, exgel.control = list(xlim = limits - mu),
        weight.control = list(renormalise = FALSE, tolerance = 0), attach.attributes = "ELRs")
  }
  exact.tail <- attr(evaluate(targets[1L], "taylor", criterion = "discrepancy"), "ELRs")
  expect_true(all(exact.tail < -4 * rowSums(w)))
  taylor <- vapply(targets, function(mu) attr(evaluate(mu, "taylor"), "ELRs"), numeric(nrow(w)))
  expect_equal(taylor, expected, tolerance = 1e-10)
  wald <- vapply(targets, function(mu) attr(evaluate(mu, "wald"), "ELRs"), numeric(nrow(w)))
  expect_true(all(is.finite(wald) & wald < -2 * rowSums(w)))
  expect_true(all(wald[, 2L] < wald[, 1L]))
})

test_that("The parabola calculator is working", {
  expect_equal(getParabola3(c(-1, 0, 2), c(-5, -4, 10)), c(2, 3, -4), tolerance = 1e-12)
  expect_equal(getParabola(3, 23, 15, 4), c(2, 3, -4), tolerance = 1e-12)
})

test_that("Sparse matrix to list conversion is working", {
  a <- rbind(rep(0,5), c(1,0,1,0,0), c(0,0.0001,0,0,0), c(0,1,0,1,1), c(1, 1, 1, 1, 1))
  al <- sparseMatrixToList(a)
  al2 <- sparseMatrixToList(a, trim = function(x) rep(0.01, length(x)))
  expect_length(al, 5)
  expect_length(al[[3]]$ct, 1)
  expect_length(al2[[3]]$ct, 0)
})

test_that("SGEL rejects an incompatible adjustment before evaluating moments", {
  rho <- function(theta, data) stop("The moment function was evaluated.")
  expect_error(SGEL(rho, 0, type = "CR", gamma = 1, chull.fail = "adjusted"), "Euclidean likelihood")
})


test_that("SGEL validates local weights and missing rows introduced by subscripts", {
  z <- c(-2, -1, 1, 3)
  rho <- function(theta, data) data - theta
  weights <- matrix(1, length(z), length(z))
  weights[1L, 2L] <- -0.5
  expect_error(SGEL(rho, 0, z, sel.weights = weights, type = "CR", gamma = 0.6, criterion = "gel",
                    weight.control = list(allow.negative = TRUE)), "Negative weights")

  compact <- rep(list(list(idx = seq_along(z), ct = rep(1, length(z)))), length(z))
  compact[[1L]]$idx[1L] <- length(z) + 1L
  expect_error(SGEL(rho, 0, z, sel.weights = compact, type = "CR", gamma = 0.6), "Non-finite observations")
})


