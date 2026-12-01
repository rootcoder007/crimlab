# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

test_that("jackcl reproduces Shortle et al. (2018) Example 5.4", {
  rt <- rbind(c(0, 3 / 4, 1 / 4), c(2 / 3, 0, 1 / 3), c(1, 0, 0))
  a <- jackcl(rt, mu = c(2, 1, 3), c = c(2, 1, 1), n = 2)
  # G(2) = 2.3086 with rho = (2/3, 1, 2/9): p(2,0,0) = (2/9) / G
  g <- 2 / 9 + 1 + 4 / 81 + 2 / 3 + 4 / 27 + 2 / 9
  expect_equal(round(g, 4), 2.3086)
  expect_equal(a$marg[1, "2"], (2 / 9) / g, tolerance = 1e-12)
  expect_equal(a$marg[3, "2"], (4 / 81) / g, tolerance = 1e-12)
  expect_equal(round(sum(a$marg[1, 2:3]), 4), 0.4492)
  expect_equal(rowSums(a$marg), c(`1` = 1, `2` = 1, `3` = 1),
      tolerance = testthat_tolerance())
  # flow balance: X_j = sum_i X_i r_ij
  expect_equal(a$tab$x, drop(a$tab$x %*% rt), tolerance = 1e-12)
  expect_equal(sum(a$tab$l), 2, tolerance = 1e-12)
  expect_output(print(a), "3 nodes and 2 customers")
})

test_that("jackcl reproduces the availabilities of Table 7.2 (Ex 7.6)", {
  rt <- rbind(c(0, 0.5, 0.5), c(0.5, 0, 0.5), c(1, 0, 0))
  av <- function(m, cb, cd, y) {
    p <- jackcl(rt, mu = c(1, 5, 5), c = c(m, cb, cd), n = m + y)$marg[1, ]
    sum(p[(m:(m + y)) + 1])
  }
  expect_equal(round(av(5, 2, 2, 3), 3), 0.938)
  expect_equal(round(av(10, 3, 3, 5), 3), 0.926)
  expect_equal(round(av(20, 4, 6, 8), 3), 0.907)
  expect_equal(round(av(30, 6, 8, 11), 3), 0.904)
  # A2 for M = 5 (at least 4 of 5 at work)
  p <- jackcl(rt, mu = c(1, 5, 5), c = c(5, 2, 2), n = 8)$marg[1, ]
  expect_equal(round(sum(p[(4:8) + 1]), 3), 0.982)
})

test_that("jackcl agrees with brute-force enumeration and a cycle", {
  rt <- rbind(c(0, 0.6, 0.4), c(0, 0, 1), c(1, 0, 0))
  mu <- c(1.5, 2, 1)
  cc <- c(1, 2, 1)
  n <- 4
  v <- c(1, 0.6, 1)
  rho <- v / mu
  ff <- function(i, m) {
    dv <- if (m < cc[i]) {
      factorial(m)
    } else {
      cc[i]^(m - cc[i]) * factorial(cc[i])
    }
    rho[i]^m / dv
  }
  s <- expand.grid(0:n, 0:n, 0:n)
  s <- s[rowSums(s) == n, ]
  w <- apply(s, 1, function(z) ff(1, z[1]) * ff(2, z[2]) * ff(3, z[3]))
  p2 <- tapply(w, s[, 2], sum) / sum(w)
  a <- jackcl(rt, mu, cc, n)
  expect_equal(as.numeric(a$marg[2, ]), as.numeric(p2), tolerance = 1e-12)
  expect_equal(a$tab$v, v, tolerance = 1e-12)
  # two single-server nodes in a cycle: p_1(m) proportional to rho^m
  b <- jackcl(rbind(c(0, 1), c(1, 0)), mu = c(1, 2), n = 3)
  q <- (1 / 2)^(0:3)
  q <- q / sum(q)
  expect_equal(as.numeric(b$marg[2, ]), q, tolerance = 1e-12)
})

test_that("jackcl refuses impossible inputs", {
  expect_error(jackcl(rbind(c(0, 0.5), c(1, 0)), 1, n = 2), "sum to 1")
  expect_error(jackcl(diag(2), 1, n = 2), "reach every other")
  expect_error(jackcl(rbind(c(0, 1), c(1, 0)), 1, n = 0), "n")
})
