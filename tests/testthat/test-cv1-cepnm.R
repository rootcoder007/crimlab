# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# cepnm(): coefficients taken from an mfccx() result, the checks of `x`
# and `win`, the print of a window and of the whole recording, the plot

test_that("cepnm() reads the coefficients of an mfccx() result", {
  set.seed(5)
  m <- mfccx(rnorm(4000), 8000, nfilt = 20, ncep = 6, ord = 0)
  a <- cepnm(m)
  b <- cepnm(m$c)
  expect_identical(a$x, b$x)
  expect_equal(unname(colMeans(a$x)), rep(0, ncol(a$x)), tolerance = 1e-12)
})

test_that("cepnm() refuses values that are not finite and a huge window", {
  x <- matrix(c(1, 2, NA, 4), 2)
  expect_error(cepnm(x), "`x` must hold finite numbers", fixed = TRUE)
  expect_error(cepnm(matrix(1:4 + 0, 2), win = 2^31 + 1),
               "`win` is too large", fixed = TRUE)
})

test_that("print names the window and plot draws two histograms", {
  set.seed(1)
  x <- matrix(rnorm(60), 20)
  w <- cepnm(x, "cmvn", win = 5)
  expect_output(expect_invisible(print(w)), "CMVN of 20 frames by 3 .*window")
  a <- cepnm(x)
  expect_output(print(a), "whole recording")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_identical(plot(w, dim = 2), w)
})
