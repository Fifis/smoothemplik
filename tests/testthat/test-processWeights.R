test_that("Default weights are correctly initialised", {
  a <- processWeights(NULL, 5)
  expect_equal(a$ct, rep(1, 5))
  expect_identical(a$nonz, 1:5)
})

test_that("Normalisation works after truncation", {
  a <- processWeights(c(1e-10, 1, 2, 0), 4, renormalise = TRUE)
  expect_equal(a$ct, c(0, 1/3, 2/3, 0))
  expect_identical(a$nonz, c(2L, 3L))
})

test_that("Exact zeros are preserved", {
  a <- processWeights(c(0, 1e-10, 1), 3, tolerance = 1e-5, truncate.to = 1e-5)
  expect_equal(a$ct, c(0, 1e-5, 1))
})

test_that("Signed weights are processed correctly", {
  a <- processWeights(c(-1e-10, 1e-10, 2, -1), 4, allow.negative = TRUE, tolerance = 1e-5, truncate.to = 1e-5)
  expect_equal(a$ct, c(0, 1e-5, 2, -1))
})

test_that("Invalid weights are rejected", {
  expect_error(processWeights(c(1, NA), 2))
  expect_error(processWeights(c(1, Inf), 2))
  expect_error(processWeights(c(-1, 2), 2))
  expect_error(processWeights(c(0, 0), 2))
  expect_error(processWeights(c(1, 2), 2, tolerance = -1))
  expect_error(processWeights(c(1, 2), 2, truncate.to = -1))
})

test_that("Complete truncation is detected before normalisation", {
  expect_error(processWeights(c(1, 2), 2, tolerance = 10, renormalise = TRUE), "total sum")
})
