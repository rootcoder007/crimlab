# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

test_that("prepri gives the White-Christie two-class result", {
  l1 <- 5 / 3
  l2 <- 10 / 3
  m1 <- 12
  m2 <- 24 / 5
  r1 <- l1 / m1
  r2 <- l2 / m2
  a <- prepri(c(l1, l2), c(m1, m2))
  expect_equal(a$tab$l[1], r1 / (1 - r1), tolerance = 1e-12)
  expect_equal(a$tab$l[2], (r2 - r1 * r2 + r1 * r2 * m2 / m1) /
                 ((1 - r1) * (1 - r1 - r2)), tolerance = 1e-12)
  expect_equal(a$w, sum(a$tab$l) / 5, tolerance = 1e-12)
  expect_equal(a$tab$wq, a$tab$w - 1 / c(m1, m2), tolerance = 1e-12)
  expect_output(print(a), "2 classes")
})

test_that("prepri reduces to M/G/1 for the top class and one class", {
  a <- prepri(c(0.2, 0.3), c(1, 2), cs2 = c(1 / 3, 0.5))
  m <- mgq(0.2, 1, cs2 = 1 / 3)
  expect_equal(a$tab$l[1], m$l, tolerance = 1e-12)
  expect_equal(prepri(0.4, 1, cs2 = 0.25)$l, mgq(0.4, 1, cs2 = 0.25)$l,
               tolerance = 1e-12)
  # the general formula literally, class 2, Erlang-2 and SCV 0.5
  es <- (1 + c(1 / 3, 0.5)) / c(1, 2)^2
  rho <- c(0.2, 0.3 / 2)
  expect_equal(a$tab$l[2], rho[2] / (1 - rho[1]) + 0.3 * sum(c(0.2, 0.3) *
                 es) / (2 * (1 - rho[1]) * (1 - sum(rho))), tolerance = 1e-12)
  # a class with no arrivals
  z <- prepri(c(0.5, 0), c(1, 1))
  expect_true(is.na(z$tab$w[2]))
  expect_equal(z$tab$l[2], 0, tolerance = testthat_tolerance())
})

test_that("prepri refuses impossible inputs", {
  expect_error(prepri(c(0.6, 0.5), 1), "not below 1")
  expect_error(prepri(c(0, 0), 1), "all 0")
  expect_error(prepri(1, 0), "mu")
})
