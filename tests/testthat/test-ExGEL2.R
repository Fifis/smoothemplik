test_that("both continuations lie above the exact log-ratio, and the scalar and vector solvers agree", {
  # The EL statistic diverges at the hull, so its continuations from interior splices are smaller.
  z <- -4:4
  ct <- 9:1
  xseq <- seq(-7, 10.5, 0.1)
  exact <- ExGEL1(z, mu = xseq, ct = ct, exgel.control = list(xlim = c(-11, 11)))
  expect_true(all(ExGEL1(z, mu = xseq, ct = ct) - exact > -1e-8))
  wald <- ExGEL2(z, mu = xseq, ct = ct)
  expect_true(all(wald - exact > -1e-8))
  expect_identical(vapply(attr(wald, c("bridge.left")), is.finite, TRUE)[["x1"]], TRUE)
  expect_equal(ExGEL2(z, c(-6, 10), type = "EL0"), ExGEL2(z, c(-6, 10), type = "EL1"), tolerance = sqrt(.Machine$double.eps))
  expect_identical(ExGEL2(z, numeric(0)), numeric(0))
  expect_error(ExGEL2(z, 0, exgel.control = list(xlim = c(-10, 10))), "strictly inside the sample range")
})
