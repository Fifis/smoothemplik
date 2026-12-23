test_that("with flat kernel weights the smoothed GEL of a location model is the unconditional GEL", {
  # An infinite bandwidth gives every local fit the whole sample with equal weights.
  y <- c(-1.2, 0.3, 2.1, -0.4, 1.5, 0.8, -2, 0.1)
  rho <- function(theta, data) data - theta
  w <- matrix(1, length(y), length(y))
  for (type in c("EL0", "ET", "HD")) {
    s <- SGEL(rho, 0.2, y, sel.weights = w, type = type, attach.attributes = TRUE)
    expect_equal(c(as.numeric(s), attr(s, "ELRs")), c(1, rep(1 / 8, 8)) * GEL(y, mu = 0.2, type = type)$logelr)
  }
  expect_identical(SGEL(rho, 0.2, y, sel.weights = w, type = "HD", minus = TRUE), -as.numeric(s))

  # With kernel weights every local dual first-order condition and moment condition holds.
  set.seed(1)
  x <- sort(rlnorm(12))
  y <- 1 + x + rnorm(12) * (1 + x)
  b <- coef(lm(y ~ x))
  rho <- function(theta, ...) y - theta[1] - theta[2] * x
  w <- kernelWeights(x, PIT = TRUE, bw = 0.4, kernel = "epanechnikov")
  w <- w / rowSums(w)
  a <- attributes(SGEL(rho, b, sel.weights = w, type = "EL0", attach.attributes = "all"))
  r <- rho(b)
  expect_named(a, c("ELRs", "residuals", "lam", "nabla", "exitcode", "probabilities"))
  expect_equal(a$residuals, r)
  expect_lt(max(abs(vapply(1:12, function(i) sum(w[i, ] * r / (1 + a$lam[i] * r)), 0))), 1e-12)
  expect_equal(t(vapply(a$probabilities, function(p) c(sum(p), sum(p * r)), c(0, 0))), cbind(rep(1, 12), 0))
})


test_that("the local GEL criterion inverts the Cressie--Read discrepancy", {
  # For a local discrepancy D, the centred GEL score is N (S - 1) / (gamma + 1) with S^-gamma = 1 + gamma (gamma + 1) D.
  score <- function(D, gamma, N) crLocalGELScore(-N * D, gamma, N)
  D <- c(0, 0.3, 2)
  expect_equal(vapply(D, score, 0, gamma = 0.6, N = 5), 5 * ((1 + 0.96 * D)^(-1/0.6) - 1) / 1.6)
  expect_equal(c(score(1, 0, 5), score(1e308, 0.6, 1)), c(5 * expm1(-1), -1 / 1.6))  # ET, and the lower bound
})


test_that("weight matrices, lists, and chunked weight functions give identical results", {
  set.seed(1)
  n <- 20
  x <- sort(rlnorm(n))
  y <- rlnorm(n) - 1
  w <- kernelWeights(pit(x), bw = 0.2, kernel = "epanechnikov")
  w <- w / rowSums(w)
  d <- data.frame(x = x, y = y)
  wfun <- function(ii, data) kernelWeights(x = pit(data$x), xout = pit(data$x)[ii], bw = 0.2, kernel = "epanechnikov")
  wlist <- function(ii, data) if (length(ii) == 1) sparseVectorToList(w[ii, ]) else sparseMatrixToList(w[ii, , drop = FALSE])
  rho <- function(theta, ...) y - theta
  a <- SGEL(rho, theta = 0, data = NULL, sel.weights = w, chunks = 1)
  invisible(capture.output(verbose <- SGEL(rho, theta = 0, data = d, sel.weights = wlist, chunks = n, verbose = TRUE)))
  expect_equal(list(SGEL(rho, theta = 0, data = d, sel.weights = wfun, chunks = 5),
                    SGEL(rho, theta = 0, data = d, sel.weights = wfun, chunks = 5, sparse = TRUE),
                    SGEL(rho, theta = 0, data = d, sel.weights = w, sparse = TRUE)), rep(list(a), 3), tolerance = 1e-14)
  # Lists drop weights below 2 eps. Kernel round-off leaves some at the window edges, and even such
  # weights enter the support and hence the convex hull, so the matrix must be trimmed to agree.
  trimmed <- SGEL(rho, theta = 0, data = d, sel.weights = w * (w >= 2 * .Machine$double.eps))
  expect_gt(abs(trimmed - a), 0.05)
  expect_equal(c(SGEL(rho, theta = 0, data = d, sel.weights = sparseMatrixToList(w)), verbose), rep(trimmed, 2), tolerance = 1e-14)

  # Trimming drops small weights from the compact rows.
  m <- rbind(rep(0, 5), c(1, 0, 1, 0, 0), c(0, 0.0001, 0, 0, 0))
  expect_identical(lengths(lapply(sparseMatrixToList(m), `[[`, "ct")), c(0L, 2L, 1L))
  expect_length(sparseMatrixToList(m, trim = function(x) rep(0.01, length(x)))[[3]]$ct, 0)

  expect_error(SGEL(rho, theta = 0, data = d, sel.weights = wfun, chunks = 1000), "'chunks' must be an integer")
  expect_error(SGEL(rho, theta = 0, data = d, sel.weights = w, chunks = 5), "must be a function returning")
  expect_error(SGEL(rho, theta = 0, data = d, sel.weights = "weights"), "must be a function, a list")
  expect_error(SGEL(rho, theta = 0, data = d, sel.weights = function(ii, data) list(1), chunks = 2), "list of wrong length")
  expect_error(SGEL(rho, theta = 0, data = d, sel.weights = function(ii, data) w[-1, ]), "incompatible dimensions")
  expect_error(SGEL(rho, theta = 0, data = d, sel.weights = function(ii, data) "Failure"), "returned an unsupported type")
})


test_that("the batched local fits reproduce GEL row by row", {
  set.seed(7)
  n <- 30
  x <- sort(runif(n))
  y <- cbind(rnorm(n) + x, rexp(n) - 1)
  w <- kernelWeights(x, bw = 0.12, kernel = "epanechnikov")
  w[1, ] <- c(2, 3, rep(0, n - 2))  # Two observations cannot surround the target: the coordinate box settles it.
  rho <- function(theta, data) y - rep(theta, each = n)
  for (type in c("EL", "ET", "QEL")) {
    s <- SGEL(rho, c(0, 0), sel.weights = w, type = type, attach.attributes = "all")
    rows <- lapply(seq_len(n), function(i) {
      GEL(y, ct = w[i, ], type = type, return.weights = TRUE, weight.control = list(renormalise = TRUE, tolerance = 0))
    })
    expect_equal(attr(s, "ELRs"), vapply(rows, function(fit) fit$logelr, 0), tolerance = 1e-12)
    expect_equal(attr(s, "lam"), unlist(lapply(rows, "[[", "lam")), tolerance = 1e-12)
    expect_equal(attr(s, "nabla"), vapply(rows, function(fit) fit$gradnorm, 0), tolerance = 1e-12)
    expect_identical(attr(s, "exitcode"), vapply(rows, function(fit) fit$exitcode, 0L))
    expect_equal(attr(s, "probabilities"), lapply(rows, "[[", "wts"), tolerance = 1e-12)
  }
  expect_identical(attr(SGEL(rho, c(0, 0), sel.weights = w, attach.attributes = "exitcode"), "exitcode")[1L], 5L)
  if (.Platform$OS.type == "unix")
    expect_identical(SGEL(rho, c(0, 0), sel.weights = w, cores = 2, attach.attributes = "all"),
                     SGEL(rho, c(0, 0), sel.weights = w, attach.attributes = "all"))
})


test_that("SGEL returns the bad value for non-finite moments and rejects an incompatible adjustment early", {
  rho <- function(theta, data) data * NA
  expect_identical(c(SGEL(rho, 0, 1:4, sel.weights = diag(4)), SGEL(rho, 0, 1:4, sel.weights = diag(4), minus = TRUE)), c(-Inf, Inf))
  rho <- function(theta, data) stop("The moment function was evaluated.")
  expect_error(SGEL(rho, 0, type = "CR", gamma = 1, chull.fail = "adjusted"), "Euclidean likelihood")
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


test_that("SGEL validates local weights and missing rows introduced by subscripts", {
  z <- c(-2, -1, 1, 3)
  rho <- function(theta, data) data - theta
  weights <- matrix(1, length(z), length(z))
  weights[1L, 2L] <- -0.5
  expect_error(SGEL(rho, 0, z, sel.weights = weights, type = "CR", gamma = 0.6, criterion = "gel",
                    weight.control = list(allow.negative = TRUE)), "Negative weights")

  # Logical masks, exclusions, row names, and repeated indices have R subscript semantics.
  # A numeric flag must give the same total, probabilities, and multipliers when tracing forces the R path.
  names(z) <- letters[1:4]
  rows <- list(list(idx = c(TRUE, FALSE, TRUE, TRUE), ct = c(2, 1e-10, 4)),
               list(idx = -2L, ct = c(1, 2, 3)), list(idx = c("b", "c"), ct = c(1, 2)),
               list(idx = c(1L, 1L, 3L), ct = c(1, 2, 4)))
  local <- function(trace, normalise = 1) SGEL(rho, 0, z, sel.weights = rows, type = "ET", attach.attributes = "all",
                                weight.control = list(renormalise = normalise, tolerance = 1e-8, truncate.to = 0.01),
                                newton.control = list(verbose = trace))
  invisible(capture.output(traced <- suppressWarnings(local(TRUE))))
  expect_identical(list(local(FALSE), local(FALSE, TRUE)), list(traced, traced))

  compact <- rep(list(list(idx = seq_along(z), ct = rep(1, length(z)))), length(z))
  compact[[1L]]$idx[1L] <- length(z) + 1L
  expect_error(SGEL(rho, 0, z, sel.weights = compact, type = "CR", gamma = 0.6), "Non-finite observations")
})


test_that("SGEL reports the failed local fits together, and force keeps them in the sum", {
  # The third observation has no neighbours, so its criterion cannot be continued.
  y <- c(-2, -1, 0, 1, 3)
  w <- matrix(1, 5, 5)
  w[3, -3] <- 0
  run <- function(...) SGEL(function(theta, data) data - theta, 0, y, sel.weights = w, type = "CR", gamma = 0.6, criterion = "gel",
                            chull.fail = "taylor", attach.attributes = "all", ...)
  failure <- tryCatch(run(), error = conditionMessage)
  expect_warning(forced <- run(force = TRUE), failure, fixed = TRUE)
  score <- crLocalGELScore(GEL(y, type = "CR", gamma = 0.6, weight.control = list(renormalise = TRUE))$logelr, 0.6, 1)
  expect_equal(c(failure, attributes(forced)[c("ELRs", "exitcode")]),
               list("SGEL failed in 1 of 5 local fits. Rows [3], exit code 4: There must be at least two unique observations for extrapolation.",
                    ELRs = c(score, score, 0, score, score), exitcode = c(NA, NA, 4L, NA, NA)))
})
