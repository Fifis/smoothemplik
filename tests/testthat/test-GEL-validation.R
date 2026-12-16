test_that("Standalone CR validates its power, moment data, counts, and extra controls", {
  z <- c(-2, -1, 1, 3)
  expect_error(CR(z, gamma = "HD"), "finite numeric scalar")
  expect_error(CR(z, mu = c(0, 1), gamma = 0.6), "length of mu")
  expect_error(CR(z, ct = c(1, 2), gamma = 0.6), "length of ct")
  expect_error(CR(z, gamma = 0.6, extra = TRUE), "Unused CR arguments")
  expect_error(CR(z, gamma = 0.6, deriv = FALSE, deriv = TRUE), "Duplicated extra arguments")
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
