test_that("kernels are symmetric densities of the stated order, and convolutions have the moments of a sum", {
  moments <- function(kernel, order, convolution = FALSE) {
    limit <- if (kernel == "gaussian") Inf else 1 + convolution
    moment <- function(p) {
      integrate(function(x) x^p * kernelFunCPP(x, kernel, order, convolution), -limit, limit, rel.tol = 1e-10)$value
    }
    c(moment(0), moment(2), moment(4))
  }
  kernels <- c("uniform", "triangular", "epanechnikov", "quartic", "gaussian")
  second <- sapply(kernels, moments, order = 2)
  fourth <- sapply(kernels, moments, order = 4)
  expect_equal(rbind(second[1, ], fourth[1:2, ]), rbind(rep(1, 5), 1, 0), ignore_attr = TRUE)
  expect_true(all(second[2, ] > 0, fourth[3, ] < 0))
  # For a sum of two independent variables, the second moments add up, and the fourth one gains 6 * m2^2.
  expect_equal(sapply(kernels, moments, order = 2, convolution = TRUE),
               rbind(1, 2 * second[2, ], 2 * second[3, ] + 6 * second[2, ]^2), ignore_attr = TRUE)
  expect_equal(sapply(kernels, moments, order = 4, convolution = TRUE), rbind(1, 0, 2 * fourth[3, ]), tolerance = 1e-7,
               ignore_attr = TRUE)

  # The kernels are symmetric, and nothing lies beyond the support, which convolution doubles.
  for (kernel in kernels[1:4]) {
    values <- mapply(kernelFunCPP, order = c(2, 4, 2, 4), convolution = c(FALSE, FALSE, TRUE, TRUE),
                     MoreArgs = list(x = c(-2.1, -0.7, 0.7, 2.1), kernel = kernel))
    expect_equal(values, rbind(0, values[3, ], values[3, ], 0))
  }
  expect_equal(list(kernelFun(c(a = 0, b = 1), "epanechnikov"), kernelFun(cbind(a = 0:1, b = 2), "epanechnikov")),
               list(c(a = 0.75, b = 0), cbind(a = c(0.75, 0), b = 0)))
  expect_error(kernelFun(1:5, kernel = "stuff"), "Invalid kernel type")
})
