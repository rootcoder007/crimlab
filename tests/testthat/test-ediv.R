# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

.qref <- function(x, y, a = 1) {
  n <- length(x)
  m <- length(y)
  e <- 2 * mean(abs(outer(x, y, "-"))^a) -
    sum(stats::dist(x)^a) / choose(n, 2) -
    sum(stats::dist(y)^a) / choose(m, 2)
  n * m / (n + m) * e
}

test_that("ediv finds the best split of the definition", {
  set.seed(4)
  x <- c(rnorm(12), rnorm(10, 2))
  for (a in c(1, 0.5)) {
    b <- .edbest(as.matrix(stats::dist(x))^a, c(1, 22), 3)
    bf <- -Inf
    for (t in 3:19) for (k in (t + 3):22) {
      q <- .qref(x[1:t], x[(t + 1):k], a)
      if (q > bf) {
        bf <- q
        bt <- t
      }
    }
    expect_equal(b, c(bt, bf), tolerance = 1e-10)
  }
  # within-segment permutations keep each segment's values
  pm <- .edperm(c(1, 5, 6, 9), c(0.9, 0.1, 0.5, 0.3, 0.7, 0.2, 0.8, 0.1,
                                 0.6))
  expect_equal(pm, c(2, 4, 3, 5, 1, 8, 6, 9, 7),
      tolerance = testthat_tolerance())
})

test_that("ediv finds clear changes in mean and in spread", {
  set.seed(5)
  x <- c(rnorm(40), rnorm(40, 4), rnorm(40, 4, 6))
  # note: segments of 40 cannot be split again with minseg = 21, so the
  # search ends without a further test whatever the permutations give
  e <- ediv(x, nperm = 49, minseg = 21, seed = 3)
  expect_no_error(drw(plot(e)))
  expect_length(e$cpts, 2L)
  expect_lte(abs(e$cpts[1] - 40), 1)
  expect_lte(abs(e$cpts[2] - 80), 1)
  expect_true(all(e$found$p[1:2] <= 0.05))
  expect_true(is.na(utils::tail(e$found$cpt, 1)))
  expect_identical(ediv(x, nperm = 49, minseg = 21, seed = 3), e)
  # a matrix series
  m <- cbind(x, rev(x))
  expect_gte(length(ediv(m, nperm = 19, minseg = 21, seed = 1)$cpts), 1)
  expect_output(print(e), "2 changes")
})

test_that("ediv on one law, refusals and plot", {
  # a periodic series: one law throughout, more even than any shuffle
  e <- ediv(rep(1:4, 20), nperm = 39, minseg = 20, seed = 2)
  expect_length(e$cpts, 0L)
  expect_equal(e$seg$n, 80L, tolerance = testthat_tolerance())
  expect_error(ediv(rnorm(30), minseg = 20), "2 \\* `minseg`")
  expect_error(ediv(rnorm(80), alpha = 3), "alpha")
  expect_error(ediv(c(1, NA, rnorm(80))), "x")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_named(plot(e), c("start", "end", "n"))
})
