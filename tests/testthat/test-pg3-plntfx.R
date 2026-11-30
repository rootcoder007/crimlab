# The consequences of the plntfx() help page: estimates shift by the
# planted effect, so bias, sd and coverage agree across effects.

test_that("plntfx() summaries follow from b_r(eff) = b_r(0) + eff", {
  set.seed(2)
  n <- 40
  dd <- data.frame(y = rnorm(n), d = rbinom(n, 1, 0.5), x = rnorm(n))
  r <- plntfx(dd, "y", "d", "x", eff = c(0, 1, 5), nrep = 50, seed = 9,
              se = "iid")$tab
  expect_equal(r$mean - r$eff, rep(r$bias[1], 3), tolerance = 1e-10)
  expect_equal(r$sd, rep(r$sd[1], 3), tolerance = 1e-10)
  expect_equal(r$cover, rep(r$cover[1], 3), tolerance = testthat_tolerance())
  expect_equal(r$rmse^2, r$bias^2 + r$sd^2 * 49 / 50, tolerance = 1e-10)
  expect_equal(r$tol, 3 * r$sd / sqrt(50), tolerance = testthat_tolerance())
  expect_gte(r$rej[3], r$rej[1])
})
