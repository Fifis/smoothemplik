test_that("prepareKernel validates its inputs and reports pointless de-duplication", {
  x <- data.frame(1:10)
  expect_error(prepareKernel(x, order = 3), "kernel order")
  expect_error(prepareKernel(x, order = 4, convolution = TRUE), "convolution kernels have been implemented")
  expect_error(prepareKernel(x, weights = 1:9), "length of 'weights'")
  expect_error(prepareKernel(x, y = matrix(1:20, ncol = 2)), "must be a numeric vector")
  expect_error(prepareKernel(x, y = matrix(1:9)), "length of 'y'")
  expect_error(prepareKernel(x, xout = cbind(1, 2), bw = 1), "same number of columns")
  expect_error(prepareKernel(x, xout = data.frame(1:3), bw = 1:2), "The bandwidths must be")
  expect_message(checkDupStat(c(0, 0, 0.2, 0)), "in input 'x' and 'xout'")
  expect_message(checkDupStat(c(0, NA, 0.2, NA)), "in input 'x'")
  expect_message(checkDupStat(c(NA, 0, NA, 0.2)), "in input 'xout'")
})


test_that("de-duplication preserves the total weight and shrinks the data", {
  set.seed(1)
  inds <- ceiling(runif(600, 0, 100))
  x.uniq <- matrix(rnorm(300), ncol = 3)
  x <- x.uniq[inds, ]
  y <- runif(100)[inds]
  xout <- x.uniq[ceiling(runif(300, 0, 100)), ]
  w <- runif(600)
  a1 <- prepareKernel(x, y, xout, w, bw = 0.5)
  a2 <- prepareKernel(x, y, xout, w, bw = 0.5, deduplicate.x = FALSE, deduplicate.xout = FALSE)
  expect_identical(a2, prepareKernel(x, y, xout, w, bw = 0.5, no.dedup = TRUE))
  expect_equal(sum(a1$weights), sum(a2$weights))
  expect_equal(unname(a2$duplicate.stats), rep(NA, 4))
  expect_lt(nrow(a1$x), nrow(a2$x))
})
