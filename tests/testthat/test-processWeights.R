test_that("processWeights truncates small counts before normalising and validates the counts", {
  expect_equal(processWeights(NULL, 3), list(ct = rep(1, 3), nonz = 1:3))
  expect_equal(processWeights(c(1e-10, 1, 2, 0), 4, renormalise = TRUE), list(ct = c(0, 1/3, 2/3, 0), nonz = 2:3))
  expect_equal(processWeights(c(0, 1e-10, 1), 3, tolerance = 1e-5, truncate.to = 1e-5)$ct, c(0, 1e-5, 1))

  # Signed counts are kept; only small positive counts are moved to the floor.
  messages <- character()
  signed <- withCallingHandlers(
    processWeights(c(-1e-10, 1e-10, 2, -1), 4, verbose = TRUE, allow.negative = TRUE, tolerance = 1e-5, truncate.to = 1e-5),
    warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_equal(signed$ct, c(-1e-10, 1e-5, 2, -1))
  expect_match(messages, "Negative weights are present|replaced with 1e-05")

  for (ct in list(c(1, NA), c(1, Inf), c(-1, 2), c(0, 0))) expect_error(processWeights(ct, 2))
  expect_error(processWeights(c(1, 2), 2, tolerance = -1), "tolerance")
  expect_error(processWeights(c(1, 2), 2, truncate.to = -1), "truncation floor")
  expect_error(processWeights(c(1, 2), 2, tolerance = 10, renormalise = TRUE), "total sum")
})
