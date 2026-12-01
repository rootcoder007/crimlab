# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

test_that("qmlfit reproduces Shortle et al. (2018) Example 7.7", {
  q <- qmlfit(na = 60, nc = 60, t = 400, tb = 300)
  expect_equal(q$tab$est, c(3 / 20, 1 / 5, 3 / 4), tolerance = 1e-12)
  expect_equal(round(q$tab$lo[3], 2), 0.52)
  expect_equal(round(q$tab$hi[3], 2), 1.07)
  expect_equal(q$tab$hi[3],
               0.75 / stats::qf(0.025, 120, 120), tolerance = 1e-12)
  expect_output(print(q), "95% intervals")
})

test_that("qmlfit intervals follow the gamma and F laws", {
  q <- qmlfit(na = 25, nc = 22, t = 50, tb = 30, level = 0.9)
  expect_equal(q$tab$lo[1], stats::qgamma(0.05, 25) / 50, tolerance = 1e-10)
  expect_equal(q$tab$hi[2], stats::qgamma(0.95, 22) / 30, tolerance = 1e-10)
  # the F interval inverts P(F(2 nc, 2 na) <= (nc/na) rho.hat / rho)
  r <- q$tab$est[3]
  expect_equal(stats::pf(22 * r / (25 * q$tab$lo[3]), 44, 50), 0.95,
               tolerance = 1e-10)
  expect_equal(stats::pf(22 * r / (25 * q$tab$hi[3]), 44, 50), 0.05,
               tolerance = 1e-10)
})

test_that("qmlfit refuses impossible inputs", {
  expect_error(qmlfit(0, 1, 1, 1), "na")
  expect_error(qmlfit(1, 1, 1, 2), "exceed")
  expect_error(qmlfit(1, 1, 1, 1, level = 1), "level")
})
