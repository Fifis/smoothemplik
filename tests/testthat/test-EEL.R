test_that("Tsao and Wu's contour points have the same deviance after each expansion", {
  z <- cbind(c(1, 3, 3, 4, 4, 6, 6, 6, 7, 8, 10), c(3, 3, 7, 1, 5, 4, 6, 9, 3, 6, 7))
  centre <- colMeans(z)
  level <- qchisq(0.95, df = 2)
  direction <- c(-1, 1)
  # Locate a point on the original 95% contour and map it into panels (b)--(d).
  radius <- brentZero(function(r) {
    deviance <- -2 * EL1(z, mu = centre + r * direction)$logelr
    if (is.finite(deviance)) deviance - level else level
  }, c(0, 4), f_lower = -level, tol = 1e-10)$root
  preimage <- centre + radius * direction
  factors <- 1 + level / (c(3, 2, 1) * nrow(z))
  fits <- Map(function(k, factor) {
    EEL(z, mu = centre + factor * radius * direction, expansion = k, return.weights = TRUE)
  }, c(3, 2, 1), factors)
  observed <- lapply(fits, function(fit) {
    list(fit$exitcode, -2 * fit$logelr, fit$preimage, fit$expansion,
         sum(fit$wts), drop(crossprod(fit$wts, z)))
  })
  expect_equal(observed, lapply(factors, function(factor) list(0L, level, preimage, factor, 1, preimage)), tolerance = 1e-8)

  # Check the fixed point and a point across the separating line y - x = 4.
  outside <- c(2, 8)
  centred <- EEL(z, mu = centre, deriv = TRUE)
  expect_equal(list(separated = diff(outside) > max(z[, 2L] - z[, 1L]), centre = centred[c("logelr", "deriv")],
                    fixed = EEL(z, mu = outside, fixed.factor = 1)$logelr, composite = -2 * EEL(z, mu = outside)$logelr),
               list(separated = TRUE, centre = list(logelr = 0, deriv = c(0, NA_real_)), fixed = -Inf, composite = 20.712425),
               tolerance = 1e-6)
})

test_that("frequency counts reproduce replication and determine Bartlett bias adjustment", {
  z <- c(a = -3, b = -1, c = 1, d = 2, ignored = NA)
  counts <- c(2L, 3L, 2L, 5L, 0L)
  repeated <- rep(unname(z), counts)
  mu <- 3.2
  fit <- EEL(z, mu = mu, ct = counts, return.weights = TRUE)
  replica <- EEL(repeated, mu = mu, return.weights = TRUE)
  normalised <- EEL(z, mu = mu, ct = counts, weight.control = list(renormalise = TRUE))
  alternate <- EEL(z, mu = mu, ct = counts, type = "EL1")
  combined <- as.numeric(rowsum(replica$wts, rep(seq_len(4L), counts[1:4])))
  expect_equal(list(fit = fit[c("preimage", "logelr", "lam")], weights = fit$wts, normalised = normalised$logelr * sum(counts),
                    normalised.preimage = normalised$preimage, alternate = alternate$logelr),
               list(fit = replica[c("preimage", "logelr", "lam")], weights = setNames(c(combined, 0), names(z)),
                    normalised = fit$logelr, normalised.preimage = fit$preimage, alternate = fit$logelr), tolerance = 1e-9)

  z <- c(-4, -1, 0, 1, 3)
  preimage <- 1.4
  counts <- list(adjusted = c(1.5, 53.56, 12.25, 4, 2.75), unadjusted = c(0.5, 0.5, 1, 0.5, 0.5))
  results <- Map(function(ct, bias.adj) {
    # Use ordinary EL and the Bartlett estimate to construct a target with a known inverse.
    n <- sum(ct)
    centre <- weighted.mean(z, ct)
    score <- EL0(z, mu = preimage, ct = ct)$logelr
    b <- as.numeric(bartlettFactor(z, weights = ct, bias.adj = bias.adj))
    factor <- 1 + b * (-2 * score)^(1 / sqrt(n)) / (2 * n)
    target <- centre + factor * (preimage - centre)
    fit <- EEL(z, mu = target, ct = ct, order = 2L)
    list(actual = c(fit$exitcode, fit$logelr, fit$preimage, fit$expansion), expected = c(0, score, preimage, factor))
  }, counts, c(TRUE, FALSE))
  expect_equal(lapply(results, `[[`, "actual"), lapply(results, `[[`, "expected"), tolerance = 1e-8)
})

test_that("the similarity maps recover known inverses and transform the derivatives", {
  z <- c(-2, -1, 0, 1, 3)
  centre <- mean(z)
  preimage <- 1.4
  original <- EL0(z, mu = preimage, deriv = TRUE)
  b <- 1.5
  factor <- 1 + b * (-2 * original$logelr)^(1 / sqrt(length(z))) / (2 * length(z))
  second <- EEL(z, mu = centre + factor * (preimage - centre), order = 2L, bartlett = b)
  fixed <- GEL(z, mu = centre + 1.5 * (preimage - centre), chull.fail = "extended", eel.control = list(fixed.factor = 1.5),
               deriv = TRUE)
  expect_equal(list(second = c(second$logelr, second$preimage, second$expansion), fixed = fixed[c("logelr", "preimage", "deriv")]),
               list(second = c(original$logelr, preimage, factor), fixed = list(logelr = original$logelr, preimage = preimage,
                    deriv = original$deriv / 1.5^c(1, 2))), tolerance = 1e-9)

  z <- c(-3, -1, 0, 1, 4)
  h <- 1e-3
  fitters <- list(first = function(mu, deriv) EEL(z, mu = mu, deriv = deriv),
                  second = function(mu, deriv) EEL(z, mu = mu, deriv = deriv, order = 2L, bartlett = 1.5),
                  ET = function(mu, deriv) GEL(c(-1, 1), mu = mu, type = "ET", chull.fail = "extended", deriv = deriv))
  results <- Map(function(fit, mu) {
    scores <- vapply(mu + c(-h, 0, h), function(m) fit(m, FALSE)$logelr, 0.0)
    difference <- c((scores[3L] - scores[1L]) / (2 * h), (scores[3L] + scores[1L] - 2 * scores[2L]) / h^2)
    list(actual = fit(mu, TRUE)$deriv, expected = difference)
  }, fitters, c(-2.5, -2.5, 1.25))
  expect_equal(lapply(results, `[[`, "actual"), lapply(results, `[[`, "expected"), tolerance = 1e-5)
})

test_that("extended GEL respects boundary deviances and reports fits in original units", {
  z <- c(-1, 1)
  parameters <- list(EL = list(type = "EL"), ET = list(type = "ET"), HD = list(type = "HD"),
                     CR.EL = list(type = "CR", gamma = "EL"), CR.unbounded = list(type = "CR", gamma = -2),
                     CR.positive = list(type = "CR", gamma = 0.6), CR.negative = list(type = "CR", gamma = -0.75))
  results <- lapply(parameters, function(args) {
    fit <- do.call(GEL, c(list(z = z, mu = 1.25, chull.fail = "extended", return.weights = TRUE), args))
    if (identical(args$gamma, "EL")) args$gamma <- -1
    reference <- do.call(GEL, c(list(z = z, mu = fit$preimage), args))
    list(actual = list(fit$exitcode, fit$logelr, sum(fit$wts), sum(fit$wts * z), fit$expansion * fit$preimage),
         expected = list(0L, reference$logelr, 1, fit$preimage, 1.25))
  })
  expect_equal(lapply(results, `[[`, "actual"), lapply(results, `[[`, "expected"), tolerance = 1e-8)

  # For ET the image of [-1, 1] ends at 1 + log(2). The unbounded CR power reaches four.
  failures <- lapply(parameters[c("ET", "HD", "CR.positive", "CR.negative")], function(args) {
    do.call(GEL, c(list(z = z, mu = 4, chull.fail = "extended"), args))[c("logelr", "exitcode")]
  })
  near.boundary <- GEL(z, mu = 1 + log(2) - 0.02, type = "ET", chull.fail = "extended")
  distant <- GEL(z, mu = 4, type = "CR", gamma = -2, chull.fail = "extended")
  expect_equal(list(failures = unname(failures), ET = is.finite(near.boundary$logelr), CR = is.finite(distant$logelr)),
               list(failures = rep(list(list(logelr = -Inf, exitcode = 4L)), 4L), ET = TRUE, CR = TRUE))

  z <- as.matrix(expand.grid(x = c(-2, 0, 1.5), y = c(-2, 1, 3)))
  target <- c(1.7, -2.4)
  units <- c(1, 1e5)
  origin <- c(50, 5e5)
  shifted <- sweep(sweep(z, 2L, units, "*"), 2L, origin, "+")
  reference <- EEL(z, mu = target, expansion = 1.5, return.weights = TRUE)
  fit <- GEL(shifted, mu = origin + units * target, chull.fail = "extended", return.weights = TRUE,
             eel.control = list(expansion = 1.5), deriv = TRUE)
  expect_equal(list(fit$logelr, fit$expansion, fit$wts, (fit$preimage - origin) / units, fit$lam * units,
                    as.numeric(crossprod(fit$wts, shifted)), fit$gradnorm < 1e-6, attr(fit, "method")),
               list(reference$logelr, reference$expansion, reference$wts, reference$preimage, reference$lam,
                    as.numeric(fit$preimage), TRUE, "EL1"), tolerance = 1e-8)
})

test_that("the extension rejects unsupported estimators, invalid controls, and degenerate inputs", {
  errors <- function(fits) {
    vapply(fits, function(fit) tryCatch({
      fit()
      ""
    }, error = conditionMessage), "")
  }
  rho <- function(...) stop("The moment function should not be evaluated.")
  fits <- list(function() GEL(c(-1, 1), type = "QEL", chull.fail = "extended"),
               function() SGEL(rho, theta = 0, type = "QEL", chull.fail = "extended"),
               function() GEL(c(-1, 1), type = "EuL", chull.fail = "extended"))
  messages <- errors(fits)
  expect_equal(messages, c(rep("Similarity mapping is unavailable for quartic empirical likelihood (QEL).", 2L),
                           "Convex-hull adjustments are unavailable for Euclidean likelihood."))

  z <- c(-2, -1, 0, 1, 3)
  fits <- list(function() EEL(cbind(z, 2 * z)), function() EEL(z, order = 2, bartlett = 0),
               function() GEL(z, chull.fail = "extended", eel.control = list(unknown = 2)))
  messages <- errors(fits)
  expect_equal(messages, c("The positive-count observations must affinely span the moment space.",
                           "Second-order EEL requires a positive finite Bartlett correction constant.",
                           "Unknown eel.control entries: unknown."))
  expect_error(GEL(z, chull.fail = "extended", eel.control = list(2)), "named list")
  expect_error(GEL(z, chull.fail = "extended", log.control = list(order = 4)), "ordinary EL logarithm")
  expect_error(EEL(z, order = 3), "order must be 1 or 2")
  expect_error(EEL(z, expansion = -1), "positive finite number")
  expect_error(EEL(z, bartlett = 2), "requires order = 2")
  expect_error(EEL(z, fixed.factor = 0.5), "at least one")
  expect_error(EEL(c(z, NA), ct = rep(1, 6)), "finite observations on the positive-count support")
})

test_that("SGEL maps the exact local discrepancies before aggregating scores", {
  z <- c(-2, -1, 1, 4)
  theta <- 4.4
  gamma <- 0.6
  w <- rbind(c(2, 1, 0, 3), c(3, 3, 2, 2), c(1, 2, 1, 4), c(2, 1, 0, 5))
  rho <- function(theta, data) data - theta
  control <- list(expansion = 1)
  local.fits <- lapply(seq_len(nrow(w)), function(i) {
    GEL(z, mu = theta, ct = w[i, ], type = "CR", gamma = gamma, chull.fail = "extended",
        eel.control = control, return.weights = TRUE)
  })
  scores <- vapply(local.fits, `[[`, 0.0, "logelr")
  probabilities <- lapply(local.fits, `[[`, "wts")
  args <- list(rho = rho, theta = theta, data = z, type = "CR", gamma = gamma, chull.fail = "extended",
               weight.control = list(renormalise = FALSE, tolerance = 0), eel.control = control, attach.attributes = "all")
  dense <- do.call(SGEL, c(args, list(sel.weights = w)))
  compact <- lapply(seq_len(nrow(w)), function(i) {
    idx <- which(w[i, ] > 0)
    list(idx = idx, ct = w[i, idx])
  })
  # Compute the centred local GEL criterion directly from the fitted probabilities.
  local.gel <- vapply(seq_len(nrow(w)), function(i) {
    idx <- compact[[i]]$idx
    counts <- w[i, idx]
    weights <- counts / sum(counts)
    mass <- sum(weights * (probabilities[[i]][idx] / weights)^(gamma + 1))^(-1 / gamma)
    sum(counts) * (mass - 1) / (gamma + 1)
  }, 0.0)
  gel <- do.call(SGEL, c(args, list(sel.weights = compact, criterion = "gel")))
  w[1, ] <- c(1, 0, 0, 0)
  degenerate <- do.call(SGEL, c(args, list(sel.weights = w, bad.value = -99)))
  expect_equal(list(dense = list(as.numeric(dense), attr(dense, "ELRs"), attr(dense, "probabilities")),
                    compact = list(as.numeric(gel), attr(gel, "ELRs"), attr(gel, "exitcode")),
                    degenerate = c(attr(degenerate, "ELRs")[1L], attr(degenerate, "exitcode")[1L])),
               list(dense = list(sum(scores), scores, probabilities), compact = list(sum(local.gel), local.gel, rep(0L, nrow(w))),
                    degenerate = c(-99, 4)), tolerance = 1e-8)
})
