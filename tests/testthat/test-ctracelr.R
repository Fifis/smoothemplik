test_that("ctracelr traces the EL profile along a segment", {
  set.seed(1)
  xy <- matrix(rexp(200), ncol = 2)
  trc <- ctracelr(xy, mu0 = c(0.5, 0.5), mu1 = c(1.5, 1.5), N = 10)
  expect_equal(nrow(trc), 11)
  expect_true(all(trc[, "exitcode"] == 0) && max(trc[, "gradnorm"]) < 1e-4)
  # In one dimension the trace is the scalar EL; this sample is symmetric about its mean 2.5.
  # The trace starts and ends outside the hull.
  x <- c(-1, 0.5, 2, 3, 4.5, 6)
  expect_output(trc <- ctracelr(x, mu0 = -2, mu1 = 7, N = 9, verbose = TRUE), "Point 9/9, NOT converged")
  expect_equal(trc[, "logelr"], vapply(-2:7, function(m) EL0(x, mu = m)$logelr, 0), ignore_attr = TRUE)
  expect_equal(trc[, "logelr"], rev(trc[, "logelr"]), ignore_attr = TRUE)
})
