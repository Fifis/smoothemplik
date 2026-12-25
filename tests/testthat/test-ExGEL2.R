test_that("both continuations lie above the exact log-ratio, and the scalar and vector solvers agree", {
  # The EL statistic diverges at the hull, so its continuations from interior splices are smaller.
  z <- -4:4
  ct <- 9:1
  mu <- c(-7, -4.1, -3.9, -1, 0, 3.8, 4.2, 10)
  exact <- sapply(mu, function(m) EL0(z, m, ct)$logelr)
  expect_true(all(ExGEL1(z, mu, ct = ct) >= exact - 1e-8, ExGEL2(z, mu, ct = ct) >= exact - 1e-8))
  expect_equal(ExGEL2(z, mu, ct = ct, type = "EL1", exgel.control = NULL), ExGEL2(z, mu, ct = ct, type = "EL0"),
               tolerance = 1e-7)
  expect_identical(ExGEL2(z, numeric(0)), numeric(0))
})

test_that("ExGEL2 joins the criterion at the splice smoothly to the Wald statistic", {
  # For these data the Wald statistic is s^2 with s = mu - 2.
  # The transformation sets the statistic and its slope at the splice s = 1.
  bridge <- function(s, statistic, slope, curvature = 2, z = c(0, 0, 4, 4)) {
    splice <- function(fit, total) list(logelr = -statistic / 2, deriv = -c(slope, curvature) / 2)
    -2 * ExGEL2(z, 2 + s, gamma = 0.6, exgel.control = list(xlim = c(1, 3)), .score.transform = splice)
  }
  s <- c(1.25, 1.75, 4)
  expect_equal(list(bridge(s, 1, 2), bridge(s, 0.75, 3)), list(s^2, c(0.75 + 3 * 0.25, s[2:3]^2)), ignore_attr = TRUE)
  h <- 1e-6
  for (splice in list(c(1.5, 2.5), c(0.5, 1),
                      c(1, 1))) {  # A growing exponential, a decaying one, and one from the Wald value
    # The attributes describe the curves of the log-ratio in terms of mu.
    fit <- bridge(4, splice[1], splice[2])
    b <- as.list(attr(fit, "bridge.right"))
    curve <- b$a0 + b$a1 * 3.1 + b$a2 * exp(b$rate * (3.1 - b$x1))
    end <- b$x2 - 2
    f <- bridge(c(1 + h, 1 + 2 * h, end - 2 * h, end - h, end + h, 1.1), splice[1], splice[2])
    expect_equal(c(f[1], (f[2] - f[1]) / h, (f[4] - f[3]) / h, f[5:6], attr(fit, "parabola.coef")),
                 c(splice, 2 * end, end^2, -2 * curve, -1 / 2), tolerance = 1e-5)
  }
  # If the slope is too steep for a bridge, the Taylor parabola is continued.
  slopes <- c(1e31, 1e200)
  messages <- capture_warnings(f <- sapply(slopes, function(slope) bridge(3, 1, slope, curvature = slope)))
  expect_equal(f, 1 + slopes * 2 + slopes * 2^2 / 2)
  expect_match(messages, "using a Taylor continuation")
  expect_error(bridge(3, 1, -1), "convex interior splice")
  expect_error(bridge(3, 1, 1, z = c(1.5, 4)), "strictly inside the sample range")
})
