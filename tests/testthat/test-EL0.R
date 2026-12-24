test_that("EL0 validates its inputs", {
  a <- -4:4
  expect_error(EL0(c(a, NA)), "Non-finite observations")
  expect_error(EL0(z = a, ct = 1/a), "Non-finite weights")
  expect_error(EL0(z = cbind(-4:4, 1:9)), "Only one-dimensional")
  expect_error(EL0(z = 1:6, ct = c(rep(1, 5), -0.9), mu = 3), "Negative weights")
  expect_error(EL0(a, ct = abs(a) * 1e-9), "total sum")
  expect_error(EL0(a, shift = 1:2), "length of shift")
  expect_error(EL0(a, log.control = list(order = 3)), "even number")
  expect_warning(capture.output(EL0(z = 1:10, mu = pi, ct = c(9:1, 1e-12), verbose = TRUE)), "Positive counts closer to 0")
})


test_that("EL0 is invariant to count scaling and equivalent to replication", {
  z <- c(a = 1, b = 2, c = 4, d = 7, e = 10)
  ct <- c(3, 1, 2, 2, 1)
  a <- EL0(z, ct = ct, mu = pi, return.weights = TRUE)
  b <- EL0(z, ct = 10 * ct, mu = pi, return.weights = TRUE)
  c <- EL0(z, ct = ct, mu = pi, return.weights = TRUE, weight.control = list(renormalise = TRUE))
  r <- EL0(rep(unname(z), ct), mu = pi, return.weights = TRUE)
  expect_equal(list(b$lam, c$lam, r$lam, b$wts, c$wts, b$logelr, c$logelr, r$logelr),
               list(a$lam, a$lam, a$lam, a$wts, a$wts, 10 * a$logelr, a$logelr / sum(ct), a$logelr))
  expect_equal(c(sum(a$wts), sum(a$wts * z)), c(1, pi))
  expect_named(a$wts, names(z))
  expect_equal(EL0(data.frame(z), ct = ct, mu = pi)$logelr, a$logelr)
})


test_that("very small counts result in bad uniroot output", {
  z <- c(0.31, 0.15, -0.25, 0.14, -0.56, 0.71, 1.03, -0.19, -0.56, 0.31, -0.08,
         1.45, -0.02, 0.44, 0.02, -0.52, 0.13, -1.3, 1.06, 0.11, 1.62, 0.36,
         -0.53, 0.47, -0.76, -1.1, 0.29, -0.45, 0, 0.08, -0.62, -0.63, -0.16,
         1.4, -1.83, 0.73, 0.44, 1.44, -0.42, 0.51, 0.37, -0.79, 1.9, 1.87, 1.29, 2.99, 1.3, -3.42)
  ct <- c(4.2e-01, 3.7e-01, 1.1e-01, 7.9e-02, 4.5e-03, 4.1e-03, 1.9e-03, 1.6e-03,
          1.0e-03, 1.0e-03, 3.2e-04, 1.9e-04, 1.6e-04, 7.3e-05, 4.5e-05, 1.9e-05,
          1.7e-05, 1.1e-05, 1.0e-05, 6.8e-06, 6.6e-06, 6.4e-06, 5.8e-06, 4.3e-06,
          1.6e-06, 4.9e-07, 8.9e-08, 5.8e-08, 4.3e-08, 4.2e-08, 3.0e-08, 1.2e-08,
          5.0e-09, 3.9e-09, 3.1e-09, 2.1e-09, 7.6e-10, 4.3e-10, 3.0e-10, 2.8e-10,
          2.3e-10, 1.3e-10, 3.1e-11, 2.1e-11, 1.9e-12, 1.3e-12, 2.8e-14, 2.0e-15)
  rEL0 <- EL0(z, ct = ct, return.weights = TRUE, weight.control = list(tolerance = 0))
  rEL1 <- EL0(z, ct = ct, return.weights = TRUE)
  expect_identical(rEL0$exitcode, 3L)  # A solution too close to the boundary, FOC not met
  expect_identical(rEL1$exitcode, 0L)
  expect_identical(length(rEL0$wts), length(rEL1$wts))
  expect_identical(sum(rEL1$wts == 0), 17L) # If the defaults change, this will break
  expect_equal(c(sum(rEL1$wts), sum(rEL1$wts * z)), c(1, 0), tolerance = 1e-10)
})


test_that("exit codes of EL0", {
  expect_identical(EL0(-4:3)$exitcode, 0L)
  expect_identical(EL0(c(-1e-8, 1:9))$exitcode, 2L)
  expect_identical(EL0(-1:8, ct = c(1e-8, rep(1, 9)), weight.control = list(tolerance = 0))$exitcode, 3L)
  expect_identical(EL0(1:5)$exitcode, 5L)
  expect_identical(EL0(c(-1, 2), ct = c(1, 0))$exitcode, 6L)  # One support point
  expect_identical(EL0(0:3)$exitcode, 7L)
  expect_identical(EL0(rep(pi, 10), mu = pi)$exitcode, 8L)
  expect_identical(EL0(rep(pi, 10), mu = 0)$exitcode, 5L)  # Identical, but not equal to mu
  # A two-sided pseudo-logarithm gives finite values on the boundary and outside the hull,
  # and inside the hull it is flagged when it is active, because the probabilities no longer sum to one.
  two <- list(order = 2, lower = 0.5, upper = 2)
  codes <- c(EL0(0:3, log.control = two)$exitcode, EL0(1:5, log.control = two)$exitcode,
             EL0(c(-3, 1, 2, 4), mu = 3.5, log.control = two)$exitcode, EL0(0:3, log.control = list(order = 2))$exitcode,
             # One finite upper limit suffices; without one, or with one out of reach, there is no fit outside the hull.
             EL0(0:3, log.control = list(order = 2, upper = c(Inf, Inf, Inf, 2)))$exitcode,
             EL0(1:5, log.control = list(order = 2))$exitcode,
             suppressWarnings(EL0(1:5, log.control = list(order = 2, upper = 1e300)))$exitcode)
  expect_identical(codes, c(9L, 10L, 11L, 7L, 9L, 5L, 4L))
  # A negative shift can make the criterion positive outside the hull.
  z <- c(1, 0.001, 0.002, 0.0015)
  expect_equal(EL0(z, shift = -0.5, log.control = two)$logelr, EL1(z, shift = -0.5, log.control = two)$logelr)
  expect_warning(EL0(1:5, verbose = TRUE), "in the convex hull")
})

test_that("EL0 uses lambda.init only in the bounded Newton fit", {
  z <- c(-1.5, -0.4, 0.3, 1.1, 2.4, 0.9)
  ct <- c(1, 2, 1, 3, 1, 2)
  expect_warning(fit <- EL0(z, 0.2, ct, lambda.init = 0.3), "lambda.init is ignored")
  expect_identical(fit, EL0(z, 0.2, ct))
  cold <- EL0(z, 0.2, ct, lower = 0.6)
  warm <- EL0(z, 0.2, ct, lower = 0.6, lambda.init = cold$lam)
  expect_lt(warm$iter, cold$iter)
  expect_equal(warm$logelr, cold$logelr, tolerance = 1e-12)
  expect_error(EL0(z, 0.2, ct, lower = 0.6, lambda.init = c(0, 0)), "length of lambda.init")

  # Repeated EL0 fits warn only once.
  for (chull.fail in c("extended", "taylor")) {
    messages <- character()
    withCallingHandlers(GEL(z, mu = 5, ct = ct, chull.fail = chull.fail, lambda.init = 0.1),
                        warning = function(w) {
                          messages <<- c(messages, conditionMessage(w))
                          invokeRestart("muffleWarning")
                        })
    expect_length(messages, 1L)
  }
})
