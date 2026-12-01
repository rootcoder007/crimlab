# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

test_that("fluidq reproduces Shortle et al. (2018) Example 8.5", {
  f <- fluidq(tb = c(0, 20, 40, 80), lam = c(10, 40, 5), mu = 20)
  expect_no_error(drw(plot(f)))
  expect_equal(f$tot, 28000 / 3, tolerance = 1e-12)
  expect_equal(f$mean, 70 / 9, tolerance = 1e-12)
  expect_equal(round(f$mean, 2), 7.78)
  expect_equal(f$clear, 200 / 3, tolerance = 1e-12)
  expect_equal(c(f$qmax, f$tmax), c(400, 40), tolerance = testthat_tolerance())
  expect_equal(f$n, 1200, tolerance = testthat_tolerance())
  # the vertices b, c, d of the book's triangle on A(t)
  p <- f$path
  expect_equal(p$a[p$t == 20], 200, tolerance = testthat_tolerance())
  expect_equal(p$a[p$t == 40], 1000, tolerance = testthat_tolerance())
  expect_equal(p$d[abs(p$t - 200 / 3) < 1e-9], 3400 / 3,
               tolerance = 1e-12)
})

test_that("fluidq reproduces Example 8.6 (a signal)", {
  r <- 5
  g <- 10
  l <- 5
  m <- 10
  f <- fluidq(tb = c(0, r, r + g), lam = l, mu = c(0, m))
  expect_equal(f$tot, l * m * r^2 / (2 * (m - l)), tolerance = 1e-12)
  expect_equal(f$mean, r / (2 * (1 - l / m) * (1 + g / r)),
               tolerance = 1e-12)
  expect_equal(f$clear, m * r / (m - l), tolerance = 1e-12)
})

test_that("fluidq agrees with a fine numerical integration", {
  tb <- c(0, 3, 7, 9, 15)
  lam <- c(2, 6, 1, 3)
  mu <- c(4, 3, 3.5, 2.5)
  f <- fluidq(tb, lam, mu)
  h <- 1e-4
  tt <- seq(0, 15, by = h)
  q <- 0
  ar <- 0
  for (s in tt[-1] - h / 2) {
    j <- findInterval(s, tb, rightmost.closed = TRUE)
    q <- max(q + (lam[j] - mu[j]) * h, 0)
    ar <- ar + q * h
  }
  expect_equal(f$tot, ar, tolerance = 1e-3)
  expect_equal(f$qend, q, tolerance = 1e-3)
  expect_equal(f$path$a - f$path$d, f$path$q, tolerance = testthat_tolerance())
  # no queue: nothing waits, nothing clears
  z <- fluidq(c(0, 1, 2), c(1, 2), 3)
  expect_equal(c(z$tot, z$qmax), c(0, 0), tolerance = testthat_tolerance())
  expect_true(is.na(z$clear))
  # still queued at the end
  e <- fluidq(c(0, 10), 5, 2)
  expect_equal(c(e$qend, e$tot), c(30, 150), tolerance = testthat_tolerance())
  expect_true(is.na(e$clear))
  expect_output(print(e), "clears at -")
})

test_that("fluidq refuses impossible inputs and plots", {
  expect_error(fluidq(0, 1, 1), "at least two")
  expect_error(fluidq(c(0, 2, 1), 1, 1), "increasing")
  expect_error(fluidq(c(0, 1), -1, 1), "lam")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  p <- plot(fluidq(c(0, 20, 40, 80), c(10, 40, 5), 20))
  expect_named(p, c("t", "a", "d", "q"))
})
