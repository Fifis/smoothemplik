test_that("Multi-variate ExGEL2 extrapolation works", {
  set.seed(1)
  X <- cbind(rchisq(30, 3), rchisq(30, 3))
  ct <- runif(30)
  e1 <- ExGEL1(X, mu = c(-1, -1),  ct = ct)
  e2 <- ExGEL2(X, mu = c(-1, -1),  ct = ct)
  e3 <- ExGEL2(X, mu = c(-1, -1))
  expect_lt(e1, 0)
  expect_lt(e2, 0)
  expect_lt(e3, e2)  # Because e2 weights are < 1 and e3 ct === 1

  # Comparing ExGEL2 vs ExGEL1 with bridges containing exp(x)
  z <- -4:4
  ct <- 9:1
  xseq <- seq(-7, 10.5, 0.1)
  xl <- range(xseq)
  a0 <- ExGEL1(z, mu = xseq, ct = ct, exgel.control = list(xlim = c(-11, 11)))
  a1 <- ExGEL1(z, mu = xseq, ct = ct)
  a2 <- ExGEL2(z, mu = xseq, ct = ct)
  # plot(xseq, a0)
  # lines(xseq, a1, col = 2)
  # lines(xseq, a2, col = 3)
  expect_true(all(a1 - a0 > -1e-8))
  expect_true(all(a2 - a0 > -1e-8))
  # cbind(a0, a2, a2 - a0)

  expect_equal(ExGEL2(z, 10, type = "EL0"), ExGEL2(z, 10, type = "EL1"), tolerance = sqrt(.Machine$double.eps))
})

test_that("Errors are caught in ExGEL2", {
  set.seed(1)
  X <- matrix(rnorm(15), ncol = 3)
  expect_error(ExGEL2(X, exgel.control = list(xlim = c(-1, 1))), "only xlim='auto'")
  expect_error(ExGEL2(X, mu = matrix(0, ncol = 1)), "mu must have d")
  expect_lt(ExGEL2(X, mu = matrix(0, ncol = 3)), 0)
  Xbar <- colMeans(X)
  expect_equal(ExGEL2(X, mu = Xbar), 0, tolerance = 1e-12)  # Actually should be around MachEps
})

test_that("Near-degenerate data sets are handled", {
  X <- cbind(1:5, 1:5)
  expect_lt(ExGEL2(X, mu = c(0, 0)), 0)
})

test_that("Same-ray functionality works", {
  X <- matrix(c(-2:2, 1, 3, 7, 5, 4), ncol = 2)
  Xbar <- colMeans(X)
  v <- c(1, -1)
  tvec <- seq(0, 5, length.out = 11)
  mu.mat <- tvec * matrix(rep(v, 11), nrow = 11, byrow = TRUE)
  mu.mat <- sweep(mu.mat, 2, Xbar, "+")
  ex <- ExGEL2(X, mu.mat)
  expect_identical(ex[1], 0)
  expect_true(all(ex[-1] < 0))
})


