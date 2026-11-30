# The share and Wilson limits of the shrs() help page.

test_that("shrs() share and limits are Wilson's in percent", {
  r <- shrs(c(a = 3, b = 7, c = 0))
  p <- c(3, 7, 0) / 10
  z <- qnorm(0.975)
  lo <- (p + z^2 / 20 - z * sqrt(p * (1 - p) / 10 + z^2 / 400)) /
    (1 + z^2 / 10)
  expect_equal(r$share, 100 * p, tolerance = testthat_tolerance())
  expect_equal(r$lower, pmax(0, 100 * lo), tolerance = 1e-12)
  expect_equal(r$lower[3], 0, tolerance = testthat_tolerance())
})
