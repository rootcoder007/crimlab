# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

rt52 <- rbind(c(0, 0.55, 0.45), c(0, 0, 0.02), c(0, 0.01, 0))

test_that("jacknw reproduces Shortle et al. (2018) Example 5.2", {
  a <- jacknw(gam = c(35, 0, 0), rt = rt52, mu = c(120, 10, 3),
              c = c(1, 3, 7))
  expect_equal(round(a$tab$lam, 3), c(35, 19.411, 16.138))
  expect_equal(round(a$tab$lq, 3), c(0.120, 0.765, 1.402))
  expect_equal(round(a$tab$l, 3), c(0.412, 2.706, 6.781))
  expect_equal(round(a$l, 3), 9.899)
  expect_equal(round(a$w, 3), 0.283)
})

test_that("jacknw agrees with the definitions", {
  gam <- c(2, 1)
  rt <- rbind(c(0, 0.5), c(0.2, 0))
  mu <- c(5, 4)
  a <- jacknw(gam, rt, mu, c = c(1, 2))
  lam <- drop(gam %*% solve(diag(2) - rt))
  expect_equal(a$tab$lam, lam, tolerance = 1e-12)
  expect_equal(lam, gam + drop(lam %*% rt), tolerance = 1e-12)
  # node 1: M/M/1, L = rho / (1 - rho)
  rho1 <- lam[1] / mu[1]
  expect_equal(a$tab$l[1], rho1 / (1 - rho1), tolerance = 1e-12)
  # node 2: M/M/2 from bdq()
  b <- bdq(lam[2], mu[2], c = 2)
  expect_equal(a$tab$l[2], b$l, tolerance = 1e-12)
  expect_equal(a$tab$wq[2], b$wq, tolerance = 1e-12)
  expect_equal(a$w, sum(a$tab$l) / 3, tolerance = 1e-12)
  # series of two M/M/1 nodes
  s <- jacknw(c(1, 0), rbind(c(0, 1), c(0, 0)), c(2, 3))
  expect_equal(s$tab$lam, c(1, 1), tolerance = testthat_tolerance())
  expect_equal(s$l, 1 + 0.5, tolerance = 1e-12)
  expect_output(print(s), "2 nodes")
})

test_that("jacknw refuses impossible inputs", {
  expect_error(jacknw(c(0, 0), diag(0, 2), c(1, 1)), "all 0")
  expect_error(jacknw(c(1, 0), diag(0, 3), c(1, 1)), "2 by 2")
  expect_error(jacknw(c(1, 0), rbind(c(0, 0.8), c(0.5, 0.6)), c(9, 9)),
               "at most 1")
  expect_error(jacknw(c(1, 0), rbind(c(0, 1), c(1, 0)), c(9, 9)),
               "never leave")
  expect_error(jacknw(c(1, 0), rbind(c(0, 1), c(0, 0)), c(2, 0.5)),
               "node 2 is not stable")
})
