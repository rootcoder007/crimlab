# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

test_that("bdq reproduces Shortle et al. (2018) Example 3.6 (M/M/3/7)", {
  a <- bdq(lam = 1, mu = 1 / 6, c = 3, k = 7)
  expect_output(print(a))
  expect_equal(a$p[1], 1 / 1141, tolerance = 1e-12)
  expect_equal(a$lq, 3528 / 1141, tolerance = 1e-12)
  # the book prints L = 9606/1141 but its value 6.06 is 6918/1141; its
  # W = 12.3 min and 30.4 cars/h come from p0 rounded to 0.00088
  expect_equal(a$l, 6918 / 1141, tolerance = 1e-12)
  expect_equal(round(a$l, 2), 6.06)
  expect_equal(a$w, 6918 / 565, tolerance = 1e-12)
  expect_equal(60 * a$lost, 60 * 576 / 1141, tolerance = 1e-12)
  expect_equal(a$w, 12.3, tolerance = 0.01)
  expect_equal(60 * a$lost, 30.4, tolerance = 0.01)
  expect_length(a$p, 8L)
  expect_equal(a$ptail, 0, tolerance = testthat_tolerance())
})

test_that("bdq reproduces Example 3.9 (five robots, two repairers)", {
  a <- bdq(lam = 1 / 30, mu = 1 / 3, c = 2, src = 5)
  expect_equal(a$p[1], 40000 / 64663, tolerance = 1e-12)
  expect_equal(a$l, 30055 / 64663, tolerance = 1e-12)
  expect_equal(a$w, 901650 / 293260, tolerance = 1e-12)
  expect_equal(a$idle, 50000 / 64663, tolerance = 1e-12)
})

test_that("bdq reproduces Example 3.10 (switching speeds)", {
  a <- bdq(lam = 1 / 30, mu = 1 / 20, mu0 = 1 / 40, ks = 2)
  expect_equal(a$p[1], 0.2, tolerance = 1e-12)
  expect_equal(a$l, 2.4, tolerance = 1e-12)
  expect_equal(a$w, 72, tolerance = 1e-12)
  b <- bdq(lam = 1 / 30, mu = 1 / 20, mu0 = 1 / 40, ks = 3)
  expect_equal(round(b$w), 89, tolerance = testthat_tolerance())
})

test_that("bdq agrees with the definitions on small cases", {
  # M/M/c with no limit: Erlang C
  lam <- 2
  mu <- 1
  c <- 3
  r <- lam / mu
  rho <- r / c
  p0 <- 1 / (sum(r^(0:(c - 1)) / factorial(0:(c - 1))) +
               r^c / (factorial(c) * (1 - rho)))
  lq <- p0 * r^c * rho / (factorial(c) * (1 - rho)^2)
  a <- bdq(lam, mu, c = c)
  expect_equal(a$p[1], p0, tolerance = 1e-12)
  expect_equal(a$lq, lq, tolerance = 1e-12)
  expect_equal(a$l, lq + r, tolerance = 1e-12)
  expect_equal(sum(a$p) + a$ptail, 1, tolerance = 1e-12)
  # Erlang B: k = c
  b <- bdq(lam, mu, c = c, k = c)
  eb <- r^c / factorial(c) / sum(r^(0:c) / factorial(0:c))
  expect_equal(b$pk, eb, tolerance = 1e-12)
  expect_equal(b$lq, 0, tolerance = testthat_tolerance())
  # a long truncated chain approaches the unlimited one
  d <- bdq(lam, mu, c = c, k = 400)
  expect_equal(d$l, a$l, tolerance = 1e-10)
  # finite source, brute-force product
  s <- 4
  n <- 0:s
  br <- (s - n) * 0.5
  de <- pmin(n, 2) * 1.5
  q <- cumprod(c(1, br[-5] / de[-1]))
  q <- q / sum(q)
  f <- bdq(0.5, 1.5, c = 2, src = s)
  expect_equal(f$p, q, tolerance = 1e-12)
  expect_equal(f$leff, sum(br * q), tolerance = 1e-12)
  expect_equal(f$wq, sum(pmax(n - 2, 0) * q) / sum(br * q),
               tolerance = 1e-12)
})

test_that("bdq refuses impossible inputs", {
  expect_error(bdq(3, 1), "not below 1")
  expect_silent(bdq(3, 1, k = 5))
  expect_error(bdq(1, 1, c = 3, k = 2), "k")
  expect_error(bdq(1, 1, src = 0), "src")
  expect_error(bdq(1, 1, ks = 1.5), "ks")
  expect_output(print(bdq(1, 1 / 6, c = 3, k = 7)), "M/M/3/7")
})
