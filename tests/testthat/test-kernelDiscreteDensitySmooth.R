test_that("the discrete smoother returns cell frequencies and cell means", {
  set.seed(1)
  x <- sort(rnorm(400))
  y <- as.numeric(runif(400) < 0.5*pnorm(x) + 0.25)
  ux <- -4:3+0.5
  x2 <- as.numeric(as.character(cut(x, -4:4, labels = ux)))
  yhat.comp <- kernelDiscreteDensitySmooth(x = x2, y = y, compact = TRUE)
  inner <- ux[2:(length(ux)-1)]
  expect_equal(as.numeric(yhat.comp$fhat), vapply(inner, function(u) mean(x2 == u), 0))
  expect_equal(yhat.comp$y, vapply(inner, function(u) mean(y[x2 == u]), 0))

  # Several discrete regressors define cells by their interaction.
  d <- data.frame(a = rep(1:2, 10), b = rep(1:4, 5))
  cell <- interaction(d, drop = TRUE, lex.order = TRUE)
  fit <- kernelDiscreteDensitySmooth(as.matrix(d), 1:20)
  expect_equal(fit$fhat, as.numeric(table(cell)[cell]) / 20)
  expect_equal(fit$y, ave(1:20, cell))
  expect_error(kernelDiscreteDensitySmooth(1:3, 1:2), "equal length")
  expect_equal(kernelDiscreteDensitySmooth(c(1, 1, 2)), list(x = c(1, 1, 2), fhat = c(2, 2, 1) / 3))
  expect_equal(kernelDiscreteDensitySmooth(c(1, 1, 2, 3, 3, 3), compact = TRUE), list(x = 1:3, fhat = c(2, 1, 3) / 6),
               ignore_attr = TRUE)
})
