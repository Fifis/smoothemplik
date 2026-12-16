test_that("Newton controls reach the selected solver through the wrappers", {
  z <- c(-2, -1, 0.5, 1.5, 3)
  invalid <- list(itermax = 0L)
  expect_error(EL(z, type = "EL1", newton.control = invalid), "Invalid iteration limit")
  expect_error(GEL(z, type = "CR", gamma = 0.6, newton.control = invalid), "Invalid iteration limit")
  expect_error(ExGEL1(z, mu = 0, gamma = 0.6, newton.control = invalid), "Invalid iteration limit")
  expect_error(ExGEL2(z, mu = 0, gamma = 0.6, newton.control = invalid), "Invalid iteration limit")
  expect_error(ctracelr(z, mu0 = 0, mu1 = 1, newton.control = invalid), "Invalid iteration limit")

  rho <- function(theta, data) data - theta
  weights <- matrix(1, length(z), length(z))
  expect_error(SGEL(rho, 0, z, sel.weights = weights, type = "ET", newton.control = invalid), "Invalid iteration limit")
})

test_that("Newton controls distinguish solver tracing from wrapper diagnostics", {
  z <- c(-2, -1, 0.5, 1.5, 3)
  trace <- capture.output(invisible(ET(z, newton.control = list(verbose = TRUE))))
  quiet <- capture.output(invisible(GEL(z, type = "ET", verbose = TRUE, newton.control = list(verbose = FALSE))))
  expect_true(any(grepl("^Iter ", trace)))
  expect_false(any(grepl("^Iter ", quiet)))

  expect_error(ET(z, newton.control = list(itermax = 10L, iters = 5L)), "Unknown newton.control entries")
  expect_error(GEL(z, type = "EuL", newton.control = list(itermax = 10L)), "only verbose")
})
