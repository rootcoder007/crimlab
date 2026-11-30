# Tests of R/crtrt.R (moved here from test-traffic.R).

test_that("crtrt: the HSM worked case and the definition", {
  # intersection 7: R_a = 1.03 of its population, MEV 24.1; the HSM prints
  # R_c = 1.40, the formula gives 1.391 (the printed value is rounded)
  rc <- 1.03 + qnorm(0.95) * sqrt(1.03 / 24.1) + 1 / (2 * 24.1)
  expect_lt(abs(rc - 1.40), 0.01)
  r <- crtrt(c(34, 10), c(24.1, 14.0))
  ra <- 44 / 38.1
  expect_equal(r$ra, rep(ra, 2), tolerance = testthat_tolerance())
  expect_equal(r$rc, ra + qnorm(0.95) * sqrt(ra / c(24.1, 14)) +
                 1 / (2 * c(24.1, 14)), tolerance = testthat_tolerance())
  expect_identical(r$flag, r$rate > r$rc)
  # P of HSM exhibit 4-46 from the level
  expect_equal(round(qnorm(c(0.85, 0.9, 0.95, 0.99, 0.995)), 3),
               c(1.036, 1.282, 1.645, 2.326, 2.576))
  g <- crtrt(c(1, 2, 3, 4), c(1, 1, 2, 2), grp = c("x", "x", "y", "y"))
  expect_equal(g$ra, c(1.5, 1.5, 7 / 4, 7 / 4))
  expect_equal(crtrt(1, 1, p = 2)$rc, 1 + 2 + 0.5,
      tolerance = testthat_tolerance())
  expect_error(crtrt(1:2, 1), "one value per value of `n`, 2")
  expect_error(crtrt(1, 1, level = 0.1), "`level` must be above 0.5")
  # Lord, Qin and Geedipally (2021), exercise 8.3: R_r = 1.19, AADT 53,896,
  # 2 years: R_c = 1.49
  m <- 53896 * 2 * 365 / 1e6
  expect_equal(round(1.19 + qnorm(0.95) * sqrt(1.19 / m) + 1 / (2 * m), 2),
               1.49)
  expect_equal(crtrt(c(4, 6), c(2, 2))$rel, c(4 / 2, 6 / 2) / 2.5,
      tolerance = testthat_tolerance())
  expect_s3_class(crtrt(1, 1), "crtrt")
  expect_error(crtrt(1, 1, level = 0.5), "`level` must be above 0.5")
  # an upper limit: above the average rate at every level allowed
  for (lv in c(0.51, 0.9, 0.95, 0.99)) {
    r <- crtrt(c(3, 9, 1), c(2, 5, 0.5), level = lv)
    expect_true(all(r$rc > r$ra))
  }
})
