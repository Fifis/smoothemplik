test_that("kernel weights: sparse storage, missing bandwidths, and dimension checks", {
  x <- seq(-5, 5, 0.02)
  g <- seq(-10, 10, 0.1)
  w1 <- kernelWeights(x, g, bw = 2, kernel = "triangular")
  w2 <- kernelWeights(x, g, bw = 2, kernel = "triangular", sparse = TRUE)
  expect_gt(object.size(w1), 3 * object.size(w2))
  expect_equal(as.vector(w1), as.vector(w2), tolerance = 1e-15)
  # The sparse Gaussian kernel leaves out only the values below the machine precision.
  X <- cbind(-9:9, 9:-9)
  expect_equal(list(as.matrix(kernelWeights(X, bw = 1, sparse = TRUE)),
                    as.matrix(kernelWeights(X, bw = 1, order = 4, sparse = TRUE))),
               list(kernelWeights(X, bw = 1), kernelWeights(X, bw = 1, order = 4)))
  # Duplicated inputs are restored to the original rows and columns.
  xd <- c(1, 2, 2, 3)
  expect_equal(kernelWeights(xd, xd[c(3, 1, 3)], bw = 1.5, deduplicate.x = TRUE, deduplicate.xout = TRUE),
               kernelWeights(xd, xd[c(3, 1, 3)], bw = 1.5))
  expect_warning(kernelWeights(1:10, PIT = TRUE), "No bandwidth supplied")
  expect_error(sparseKernelWeightsOneCPP(1:10, 2:11, bw = 1:9), "bw and xout must have")
})
