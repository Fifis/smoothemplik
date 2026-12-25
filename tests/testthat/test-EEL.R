test_that("EEL has the value of ordinary EL at the preimage of the similarity map", {
  # The observations are from Figure 1 of Tsao and Wu (2013).
  z <- cbind(c(1, 3, 3, 4, 4, 6, 6, 6, 7, 8, 10), c(3, 3, 7, 1, 5, 4, 6, 9, 3, 6, 7))
  centre <- colMeans(z)
  ray <- c(-2, 2)
  score <- EL1(z, mu = centre + ray, deriv = TRUE)
  fields <- c("exitcode", "logelr", "preimage", "expansion")
  mapped <- function(factor, ...) unlist(EEL(z, mu = centre + factor * ray, ...)[fields])
  expected <- function(factor) c(exitcode = 0, logelr = score$logelr, preimage = centre + ray, expansion = factor)
  first <- 1 - 2 * score$logelr / (3 * 11)
  second <- 1 + bartlettFactor(z) * (-2 * score$logelr)^(1 / sqrt(11)) / (2 * 11)
  expect_equal(list(mapped(first, expansion = 3), mapped(second, order = 2), mapped(1.5, fixed.factor = 1.5)),
               list(expected(first), expected(as.numeric(second)), expected(1.5)))
})

test_that("EEL treats counts as replication and drops the rows without counts", {
  z <- c(a = -3, b = -1, c = 1, d = 2, ignored = NA)
  ct <- c(2, 3, 2, 5, 0)
  fit <- EEL(z, mu = 3.2, ct = ct, order = 2, return.weights = TRUE, verbose = TRUE,
             newton.control = list(verbose = FALSE))
  replica <- EEL(rep(unname(z), ct), mu = 3.2, order = 2, type = "EL1", return.weights = TRUE)
  fields <- c("preimage", "logelr", "lam", "expansion")
  expect_equal(fit[c(fields, "wts")],
               c(replica[fields], list(wts = c(tapply(replica$wts, rep(names(z), ct), sum), ignored = 0))))
})

test_that("the derivatives of the extended criterion match finite differences in any units", {
  h <- 1e-3
  derivatives <- function(f, mu) {
    score <- sapply(mu + c(-h, 0, h), function(m) f(m, deriv = FALSE)$logelr)
    rbind(f(mu, deriv = TRUE)$deriv, c((score[3] - score[1]) / (2 * h), (score[1] - 2 * score[2] + score[3]) / h^2))
  }
  z <- c(-3, -1, 0, 1, 4)  # The first target below is their mean
  # The ray from the mean (0, 600) to (0, 600 + mu) has the length mu.
  X <- cbind(c(-2, -1, 0, 1, 2), 1000 * c(1, -2, 0, 3, 1))
  results <- cbind(derivatives(function(mu, ...) EEL(z, mu, ...), 0.2),
                   derivatives(function(mu, ...) EEL(z, mu, fixed.factor = 1.5, ...), 3),
                   derivatives(function(mu, ...) EEL(z, mu, order = 2, bartlett = 1.5, ...), -2.5),
                   derivatives(function(mu, ...) GEL(-1:1, mu = mu, type = "ET", chull.fail = "extended", ...), 1.25),
                   derivatives(function(mu, ...) GEL(1000 * X, mu = c(0, 6e5 + mu), chull.fail = "extended", ...), 1))
  expect_equal(results[1, ], results[2, ], tolerance = 1e-5)
})

test_that("the similarity map of every power ends where its deviance is finite at the hull", {
  # For ET the image of [-1, 1] ends at 1 + log(2). EL and the powers below -1 are unbounded.
  code <- function(mu, ...) GEL(c(-1, 1), mu = mu, chull.fail = "extended", ...)$exitcode
  # Within the image, positive powers may assign a zero probability, here to the third observation.
  fit <- GEL(c(-1, 1, 10), c(1, 3, 6), type = "CR", gamma = 2, chull.fail = "extended", return.weights = TRUE,
             eel.control = list(fixed.factor = 1.01))
  expect_equal(c(code(4, type = "CR", gamma = "EL"), code(4, type = "CR", gamma = -2), code(1.67, type = "ET"),
                 code(1.72, type = "ET"), code(4, type = "HD"), code(4, type = "CR", gamma = 0.6),
                 fit$exitcode, fit$wts[3]), c(0, 0, 0, 4, 4, 4, 0, 0))
})

test_that("SGEL maps every local criterion separately", {
  z <- c(-2, -1, 1, 4)
  w <- rbind(c(2, 1, 0, 3), c(3, 3, 2, 2), c(1, 2, 1, 4), c(1, 0, 0, 0))
  args <- list(type = "CR", gamma = 0.6, chull.fail = "extended", eel.control = list(expansion = 1))
  local <- function(ct) do.call(GEL, c(list(z, ct, 4.4), args))$logelr
  smooth <- function(...) {
    SGEL(function(theta, data) data - theta, 4.4, z, w, weight.control = list(renormalise = FALSE),
         attach.attributes = "ELRs", ...)
  }
  expect_equal(attr(do.call(smooth, args), "ELRs"), apply(w, 1, local))  # The last row has one observation only
})

test_that("the similarity mapping rejects unknown controls and stops or returns a failed fit", {
  z <- c(-2, -1, 0, 1, 3)
  extended <- function(...) GEL(..., chull.fail = "extended")
  expect_error(extended(z, eel.control = list(factor = 2)), "Unknown eel.control entries: factor")
  expect_error(EEL(z * 1e160, order = 2), "finite Bartlett")
  # GEL returns these failures: identical moments, no Bartlett factor, and a premature stop.
  expect_match(capture_warnings(constant <- extended(c(1, 1), deriv = TRUE, verbose = TRUE)), "affinely span")
  premature <- list(verbose = TRUE, gradtol = 0.1)
  capture.output(expect_warning(stopped <- extended(z, mu = 1, type = "HD", deriv = TRUE, newton.control = premature,
                                                    eel.control = list(fixed.factor = 1.5)),
                                "did not satisfy the mass and moment constraints"))
  fits <- list(constant, stopped, extended(z * 1e160, scale = FALSE, eel.control = list(order = 2), deriv = TRUE))
  expect_equal(lapply(fits, "[", c("exitcode", "logelr", "deriv")),
               rep(list(list(exitcode = 4L, logelr = -Inf, deriv = c(NA_real_, NA))), 3))
})
