test_that("the univariate factor is the DiCiccio--Hall--Romano moment formula, invariant to counts and affine maps", {
  x <- c(-2, -1, 0, 0, 1, 3, 4)
  ct <- c(1, 2, 3, 1, 2, 1, 1)
  y <- rep(x, ct)
  m <- function(k) mean((y - mean(y))^k)
  b <- bartlettFactor(x, ct)
  expect_equal(as.numeric(bartlettFactor(x, ct, bias.adj = FALSE)), m(4) / m(2)^2 / 2 - m(3)^2 / m(2)^3 / 3)
  expect_equal(list(replicated = bartlettFactor(y), affine = bartlettFactor(5 - 3 * x, ct),
                    centred = bartlettFactor(x - mean(y), ct, centre = FALSE)), list(replicated = b, affine = b, centred = b))

  # Small samples fall back to the unadjusted estimate, which is admissible by Pearson's inequality.
  expect_warning(b5 <- bartlettFactor(c(-1, -1, 0, 1, 1)), "below its theoretical minimum")
  expect_equal(as.numeric(b5), 0.5 * 0.8 / 0.8^2)
  expect_warning(bartlettFactor(1:3), "requires n > 4")
  expect_error(bartlettFactor(1:5, weights = -1:3), "non-negative finite")
  expect_error(bartlettFactor(cbind(1:5, 6:2)), "rank-deficient")
})


test_that("the multivariate factor is the whitened tensor formula and is affine invariant", {
  g <- cbind(c(-2, -1, 0, 1, 3, 0, 2, -1), c(1, 0, -1, 2, 0, 3, -2, 1), c(0, 2, 1, -1, 1, 0, 1, 3))
  # b = {E|Z|^4 / 2 - sum_rst E(Z_r Z_s Z_t)^2 / 3} / q for whitened moments Z.
  gc <- sweep(g, 2, colMeans(g))
  e <- eigen(crossprod(gc) / nrow(g), symmetric = TRUE)
  Z <- gc %*% e$vectors %*% diag(1 / sqrt(e$values))
  third <- apply(expand.grid(1:3, 1:3, 1:3), 1, function(i) mean(Z[, i[1]] * Z[, i[2]] * Z[, i[3]]))
  b <- bartlettFactor(g, bias.adj = FALSE)
  A <- matrix(c(2, 1, 0, -1, 3, 1, 0.5, 0, 1), 3)
  expect_equal(c(b, bartlettFactor(g %*% A + 7, bias.adj = FALSE)),
               rep((mean(rowSums(Z^2)^2) / 2 - sum(third^2) / 3) / 3, 2))
  expect_equal(attr(bartlettFactor(g), "unadjusted"), as.numeric(b))

  # In a symmetric sample, the third moments vanish and the adjusted b2 is truncated at zero.
  h <- rbind(c(1, 2), c(2, -1), c(-1, 3), c(3, 1), c(0.5, -2))
  symmetric <- bartlettFactor(rbind(h, -h))
  expect_equal(c(attr(symmetric, "components")[2], attr(symmetric, "unadjusted.components")[2]), c(0, 0))
  expect_true(attr(symmetric, "b2.truncated"))
  expect_warning(bartlettFactor(rbind(c(1, 0), c(0, 1), c(-1, 0), c(0, -1), c(1, 1), c(-1, -1))), "admissible range")
})
