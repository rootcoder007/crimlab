# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

a14 <- c(0, 2, 3, 6, 7, 8, 12, 14, 19, 20, 24, 26)
s14 <- c(1, 3, 6, 2, 1, 1, 1, 2, 5, 1, 1, 3)

test_that("qsamp reproduces Shortle et al. (2018) Table 1.6", {
  q <- qsamp(a14, s14)
  expect_equal(q$tab$u, c(0, 2, 5, 11, 13, 14, 15, 16, 19, 24, 25, 26),
      tolerance = testthat_tolerance())
  expect_equal(q$tab$d, c(1, 5, 11, 13, 14, 15, 16, 18, 24, 25, 26, 29),
      tolerance = testthat_tolerance())
  expect_equal(q$tab$wq, c(0, 0, 2, 5, 6, 6, 3, 2, 0, 4, 1, 0),
      tolerance = testthat_tolerance())
  expect_equal(q$tab$w, c(1, 3, 8, 7, 7, 7, 4, 4, 5, 5, 2, 3),
      tolerance = testthat_tolerance())
  expect_equal(q$tab$t, c(2, 1, 3, 1, 1, 4, 2, 5, 1, 4, 2, NA),
      tolerance = testthat_tolerance())
  expect_equal(c(q$wq, q$w), c(29, 56) / 12, tolerance = 1e-12)
  expect_equal(c(q$lq, q$l, q$lam), c(1, 56 / 29, 12 / 29),
               tolerance = 1e-12)
  expect_equal(q$h, 29, tolerance = testthat_tolerance())
  # the time average of N(t): (1 * 10 + 2 * 9 + 3 * 4 + 4 * 4) / 29
  p <- q$path
  tm <- tapply(diff(p$t), head(p$n, -1), sum)
  expect_equal(as.numeric(tm[c("1", "2", "3", "4")]), c(10, 9, 4, 4),
      tolerance = testthat_tolerance())
  expect_equal(sum(diff(p$t) * head(p$n, -1)) / 29, q$l, tolerance = 1e-12)
})

test_that("qsamp follows Lindley's equation and the c-server rule", {
  set.seed(3)
  at <- cumsum(stats::rexp(40))
  st <- stats::rexp(40, 1.2)
  q <- qsamp(at, st)
  w <- numeric(40)
  for (i in 2:40) w[i] <- max(w[i - 1] + st[i - 1] - (at[i] - at[i - 1]), 0)
  expect_equal(q$tab$wq, w, tolerance = 1e-12)
  # two servers, brute force: each takes the server free first
  q2 <- qsamp(at, st, c = 2)
  f <- c(-Inf, -Inf)
  u <- numeric(40)
  for (i in 1:40) {
    k <- which.min(f)
    u[i] <- max(at[i], f[k])
    f[k] <- u[i] + st[i]
  }
  expect_equal(q2$tab$u, u, tolerance = 1e-12)
  expect_true(all(q2$tab$wq <= q$tab$wq + 1e-12))
  expect_equal(q2$util, sum(st) / (2 * (max(u + st) - at[1])),
               tolerance = 1e-12)
  # many servers: nobody waits
  expect_equal(qsamp(at, st, c = 40)$wqmax, 0, tolerance = testthat_tolerance())
})

test_that("qsamp edge cases and refusals", {
  one <- qsamp(5, 2)
  expect_equal(c(one$h, one$l, one$wq), c(2, 1, 0),
      tolerance = testthat_tolerance())
  expect_error(qsamp(c(1, 0), c(1, 1)), "sort the log")
  expect_error(qsamp(c(0, 1), 1), "one value per arrival")
  expect_error(qsamp(c(0, 1), c(1, -1)), "st")
  expect_output(print(qsamp(a14, s14)), "12 customers")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_named(plot(qsamp(a14, s14)), c("t", "n"))
})
