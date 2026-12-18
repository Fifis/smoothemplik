test_that("ExGEL1 is the exact log-ratio between the splice points and the recorded Taylor parabola beyond them", {
  z <- c(1, 4, 5, 5, 6, 6)
  ct <- 1:6
  xseq <- seq(0, 7, 0.2)
  exact <- ExGEL1(z, xseq, ct = ct, exgel.control = list(xlim = c(-1, 8)))  # No extrapolation
  fit <- ExGEL1(z, xseq, ct = ct, exgel.control = list(xlim = c(2.5, 5.5)))
  inside <- xseq >= 2.5 & xseq <= 5.5
  expect_identical(fit[inside], exact[inside])
  expect_true(all(is.finite(fit)) && all(fit[!inside] > exact[!inside]))
  for (side in c("left", "right")) {
    abc <- attr(fit, paste0("parabola.", side))
    tail <- if (side == "left") xseq < 2.5 else xseq > 5.5
    expect_equal(as.numeric(fit[tail]), abc[1] * xseq[tail]^2 + abc[2] * xseq[tail] + abc[3])
    expect_equal(getParabola3(xseq[tail][1:3], fit[tail][1:3]), abc)
  }
  # The scalar and vector solvers give the same continuation; a cut level fixes the splice points.
  expect_equal(ExGEL1(z, xseq, ct = ct, type = "EL0"), ExGEL1(z, xseq, ct = ct, type = "EL1"), tolerance = 1e-8)
  searched <- ExGEL1(z, xseq, ct = ct, exgel.control = list(fmax = qchisq(0.999, 1)))
  xlim <- attr(searched, "xlim")
  expect_equal(-2 * ExGEL1(z, xlim, ct = ct, exgel.control = list(xlim = c(-1, 8))), rep(qchisq(0.999, 1), 2), ignore_attr = TRUE)
  expect_identical(searched[xseq > xlim[1] & xseq < xlim[2]], exact[xseq > xlim[1] & xseq < xlim[2]])
})


test_that("the parabola helpers reject degenerate abscissae", {
  expect_equal(getParabola(3, 23, 15, 4), c(2, 3, -4), tolerance = 1e-12)
  expect_identical(getParabola(NA, 1, 1, 1), rep(NA_real_, 3))
  expect_identical(getParabola3(c(-1, 0, NA), 1:3), rep(NA_real_, 3))
  expect_error(getParabola3(1:2, 1:2), "length 3")
  expect_error(getParabola3(c(0, 0, 1), 1:3), "must be distinct")
  expect_warning(getParabola3(c(0, 1e-9, 2e-9), c(0, 1, 3)), "Poor quality")
})
