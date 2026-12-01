# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

test_that("erlcost minimises c cs + cw L computed from the definitions", {
  lam <- 12
  mu <- 4
  r <- 3
  a <- erlcost(lam, mu, cs = 30, cw = 40)
  lmmc <- function(k) {
    rho <- r / k
    p0 <- 1 / (sum(r^(0:(k - 1)) / factorial(0:(k - 1))) +
                 r^k / (factorial(k) * (1 - rho)))
    p0 * r^k * rho / (factorial(k) * (1 - rho)^2) + r
  }
  cc <- 4:24
  cost <- cc * 30 + 40 * vapply(cc, lmmc, 0)
  expect_equal(a$tab$c, cc, tolerance = testthat_tolerance())
  expect_equal(a$tab$cost, cost, tolerance = 1e-12)
  expect_equal(a$cstar, cc[which.min(cost)], tolerance = testthat_tolerance())
  expect_equal(a$cost, min(cost), tolerance = 1e-12)
  # the same through bdq()
  expect_equal(a$tab$l[2], bdq(lam, mu, c = 5)$l, tolerance = 1e-12)
  # charged on Lq, and free servers: as many as allowed
  b <- erlcost(lam, mu, cs = 30, cw = 40, on = "lq")
  expect_equal(b$tab$cost, cc * 30 + 40 * (vapply(cc, lmmc, 0) - r),
               tolerance = 1e-12)
  expect_warning(erlcost(lam, mu, cs = 0, cw = 1, cmax = 6), "cmax")
  # costly servers, free waiting: the smallest stable number
  expect_equal(erlcost(lam, mu, cs = 1, cw = 0)$cstar, 4,
      tolerance = testthat_tolerance())
  expect_output(print(a), "c\\* =")
})

test_that("erlcost refuses impossible inputs", {
  expect_error(erlcost(1, 1, cs = -1, cw = 1), "cs")
  expect_error(erlcost(1, 1, cs = 1, cw = 1, on = "w"), "on")
  expect_error(erlcost(5, 1, cs = 1, cw = 1, cmax = 4), "cmax")
})
