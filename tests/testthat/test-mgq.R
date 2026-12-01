# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

test_that("mgq reproduces Shortle et al. (2018) Example 6.2", {
  a <- mgq(lam = 10 / 60, mu = 1 / 5.5, cs2 = (4 / 5.5)^2)
  expect_output(print(a))
  expect_identical(a$method, "PK")
  expect_equal(a$l, 8.625, tolerance = 1e-10)
  expect_equal(a$w, 51.75, tolerance = 1e-10)
  # the present M/M/1: L = 5, W = 30 min
  b <- mgq(lam = 10 / 60, mu = 1 / 5)
  expect_equal(c(b$l, b$w), c(5, 30), tolerance = 1e-10)
  # deterministic service after training: L = 6.0 (minimum)
  d <- mgq(lam = 10 / 60, mu = 1 / 5.5, cs2 = 0)
  expect_equal(round(d$l, 1), 6.0)
})

test_that("mgq equals the formulas computed from the definitions", {
  lam <- 0.5
  mu <- 0.2
  c <- 3
  cs2 <- 0.6
  ca2 <- 0.8
  r <- lam / mu
  rho <- r / c
  p0 <- 1 / (sum(r^(0:(c - 1)) / factorial(0:(c - 1))) +
               r^c / (factorial(c) * (1 - rho)))
  cc <- r^c / (factorial(c) * (1 - rho)) * p0
  wq <- (ca2 + cs2) / 2 * r^c * p0 / (c * factorial(c) * (1 - rho)^2) / mu
  a <- mgq(lam, mu, cs2 = cs2, c = c, ca2 = ca2)
  expect_identical(a$method, "AC")
  expect_equal(a$pw, cc, tolerance = 1e-12)
  expect_equal(a$wq, wq, tolerance = 1e-12)
  expect_equal(a$w, wq + 1 / mu, tolerance = 1e-12)
  expect_equal(a$lq, lam * wq, tolerance = 1e-12)
  expect_equal(a$l, lam * (wq + 1 / mu), tolerance = 1e-12)
  # Pollaczek-Khinchine through E[S^2]
  s2 <- 0.7 / mu^2
  b <- mgq(0.1, mu, cs2 = 0.7)
  expect_equal(b$wq, 0.1 * (s2 + 1 / mu^2) / (2 * (1 - 0.1 / mu)),
               tolerance = 1e-12)
  # c = 1: Kingman's G/G/1 form
  k <- mgq(0.1, 0.25, cs2 = 0.5, ca2 = 2)
  expect_equal(k$wq, (2 + 0.5) / 2 * 0.4 / 0.6 / 0.25, tolerance = 1e-12)
})

test_that("mgq refuses impossible inputs", {
  expect_error(mgq(1, 1), "not below 1")
  expect_error(mgq(3, 1, c = 2), "not below 1")
  expect_error(mgq(-1, 1), "lam")
  expect_error(mgq(1, 2, cs2 = -1), "cs2")
  expect_error(mgq(1, 2, c = 1.5), "c")
  expect_output(print(mgq(0.5, 1)), "Pollaczek")
})
