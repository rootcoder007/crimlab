# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# optimal partitioning without pruning, from the definition
.opref <- function(y, pen, s2, ms = 1) {
  n <- length(y)
  cs <- function(s, t) sum((y[(s + 1):t] - mean(y[(s + 1):t]))^2) / s2
  f <- c(-pen, rep(Inf, n))
  la <- integer(n + 1)
  for (t in seq_len(n)) for (s in 0:(t - 1)) {
    if (t - s < ms) next
    v <- f[s + 1] + cs(s, t) + pen
    if (v < f[t + 1]) {
      f[t + 1] <- v
      la[t + 1] <- s
    }
  }
  cp <- integer(0)
  t <- n
  while (t > 0) {
    s <- la[t + 1]
    if (s > 0) cp <- c(s, cp)
    t <- s
  }
  list(cp = cp, cost = f[n + 1])
}

test_that("cpelt finds the optimal partition of the definition", {
  set.seed(7)
  y <- c(rnorm(25, 0), rnorm(20, 3), rnorm(15, -1), rnorm(20, 2))
  for (pen in c(2, 2 * log(80), 30)) {
    p <- cpelt(y, pen = pen, s2 = 1)
    r <- .opref(y, pen, 1)
    expect_equal(p$cpts, r$cp, tolerance = testthat_tolerance())
    expect_equal(p$cost, r$cost, tolerance = 1e-9)
  }
  p3 <- cpelt(y, pen = 5, s2 = 1, minseg = 4)
  r3 <- .opref(y, 5, 1, 4)
  expect_equal(p3$cpts, r3$cp, tolerance = testthat_tolerance())
  expect_true(all(p3$seg$n >= 4))
  # the default finds the two changes of a clear signal
  d <- cpelt(c(rep(0, 30), rep(5, 30), rep(1, 30)) + rnorm(90, sd = 0.3))
  expect_equal(d$cpts, c(30L, 60L), tolerance = testthat_tolerance())
  expect_equal(d$seg$mean[2], 5, tolerance = 0.1)
  expect_equal(d$pen, 2 * log(90), tolerance = testthat_tolerance())
})

test_that("cpelt agrees with changepoint", {
  set.seed(9)
  y <- c(rnorm(50, 0), rnorm(50, 2), rnorm(50, 0.5))
  # cpt.mean(method = "PELT", pen.value = 10) of changepoint, stored in
  # ref/cpelt.txt by dev/ref/cpelt.R
  cp <- refget("cpelt")
  expect_equal(sum(y), cp$inp, tolerance = 1e-12, info = "inputs changed")
  expect_equal(cpelt(y, pen = 10, s2 = 1)$cpts, cp$cpts,
      tolerance = testthat_tolerance())
})

test_that("cpelt edge cases, refusals and plot", {
  expect_equal(cpelt(rep(2, 10))$cpts, integer(0),
      tolerance = testthat_tolerance())
  expect_equal(cpelt(c(1, 2), pen = 0, s2 = 1)$cpts, 1L,
      tolerance = testthat_tolerance())
  expect_error(cpelt(1), "at least two")
  expect_error(cpelt(c(1, NA, 2)), "y")
  expect_error(cpelt(1:5, s2 = 0), "s2")
  expect_output(print(cpelt(rep(2, 10))), "0 changes")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_named(plot(cpelt(c(1, 1, 1, 5, 5, 5), s2 = 1)),
               c("start", "end", "n", "mean"))
})
