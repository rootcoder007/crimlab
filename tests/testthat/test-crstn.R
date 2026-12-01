# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

y20 <- c(0, 0, 3, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 4, 0, 0, 1, 0, 0, 0)

test_that("crstn follows the Croston and SBA recursions by hand", {
  # first demand 3 at period 3: z = 3, p = 3; then 1 after 4 periods,
  # 2 after 2, 4 after 5, 1 after 3 (a = 0.2)
  z <- 3
  p <- 3
  for (v in list(c(1, 4), c(2, 2), c(4, 5), c(1, 3))) {
    z <- z + 0.2 * (v[1] - z)
    p <- p + 0.2 * (v[2] - p)
  }
  a <- crstn(y20, a = 0.2, h = 3)
  expect_output(print(a))
  expect_equal(a$z, z, tolerance = 1e-12)
  expect_equal(a$p, p, tolerance = 1e-12)
  expect_equal(a$fc, rep(z / p, 3), tolerance = 1e-12)
  s <- crstn(y20, a = 0.2, type = "sba")
  expect_equal(s$fc, 0.9 * z / p, tolerance = 1e-12)
  expect_true(all(is.na(a$fit[1:3])))
  expect_equal(a$fit[4], 1, tolerance = 1e-12)
  expect_equal(a$mse, mean((y20 - a$fit)[4:20]^2), tolerance = 1e-12)
  expect_output(print(s), "sba forecast")
})

test_that("crstn follows the TSB recursion by hand", {
  d <- 1 / 3
  z <- 3
  for (t in 4:20) {
    d <- d + 0.1 * ((y20[t] > 0) - d)
    if (y20[t] > 0) z <- z + 0.2 * (y20[t] - z)
  }
  b <- crstn(y20, a = 0.2, b = 0.1, type = "tsb")
  expect_equal(b$d, d, tolerance = 1e-12)
  expect_equal(b$fc, d * z, tolerance = 1e-12)
  expect_null(b$p)
  # TSB decays through a run of zeros; Croston does not move
  y <- c(2, 0, 3, rep(0, 10))
  expect_lt(crstn(y, type = "tsb")$fc, crstn(y[1:3], type = "tsb")$fc)
  expect_equal(crstn(y)$fc, crstn(y[1:3])$fc, tolerance = testthat_tolerance())
})

test_that("crstn edge cases and refusals", {
  one <- crstn(c(0, 0, 5))
  expect_equal(one$fc, 5 / 3, tolerance = testthat_tolerance())
  expect_true(is.na(one$mse))
  expect_error(crstn(c(0, 0)), "above 0")
  expect_error(crstn(c(1, -1)), "y")
  expect_error(crstn(y20, a = 0), "a")
  expect_error(crstn(y20, type = "ses"), "type")
})
