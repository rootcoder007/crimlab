# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# evfac(): the print and plot of a grid and of a table of biases, and the
# refusals of a matrix of blocks

test_that("print shows Fisher or the truncated product, a grid or a table", {
  f <- evfac(c(0.0505, 0.0601))
  out <- capture.output(v <- print(f))
  expect_identical(v, f)
  expect_identical(out[1L], "evfac: 2 factors, Fisher's method")
  g <- evfac(list(c(0.01, 0.02, 0.04), c(0.03, 0.05)), trunc = 0.1)
  expect_false(is.null(g$tab))
  expect_output(print(g), "truncated product at 0.1")
  set.seed(2)
  y <- matrix(rnorm(30), 10)
  expect_output(print(evfac(y = y)), "evfac: ")
})

test_that("plot draws the bars of a grid and the map of a table", {
  f <- evfac(c(0.0505, 0.0601))
  g <- evfac(list(c(0.01, 0.02, 0.04), c(0.03, 0.05)), trunc = 0.1)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(plot(f))
  expect_no_error(plot(g))
})

test_that("a matrix of blocks is refused when empty or not finite", {
  y <- data.frame(a = c(1, NA), b = c(NA, 2), c = c(3, 4))
  expect_error(evfac(y = y, narm = TRUE), "`y` has no complete block",
               fixed = TRUE)
  y <- data.frame(a = c(1, 2), b = c(Inf, 2), c = c(3, 4))
  expect_error(evfac(y = y), "`y` must be finite", fixed = TRUE)
})
