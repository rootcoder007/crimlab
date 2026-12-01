# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# cldfr(): a data frame of features, the checks of `x` and `new`, and the
# plot of one discriminant function and of two

cvcl <- function() {
  set.seed(21)
  spk <- rep(letters[1:5], each = 6)
  x <- matrix(rnorm(90), 30) +
    matrix(rnorm(15, sd = 2), 5)[as.integer(factor(spk)), ]
  list(x = x, spk = spk)
}

test_that("cldfr() reads a data frame and refuses bad features", {
  d <- cvcl()
  expect_identical(cldfr(as.data.frame(d$x), d$spk)$ev, cldfr(d$x, d$spk)$ev)
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(cldfr(replace(d$x, 1L, NA), d$spk), "`x` must be a finite numeric matrix")
  e(cldfr(d$x, d$spk, new = d$x[1:2, 1:2]),
    "`new` must be a finite numeric matrix of 3 columns")
})

test_that("plot draws one function against the speaker, or two", {
  d <- cvcl()
  f <- cldfr(d$x, d$spk, k = 1)
  g <- cldfr(d$x, d$spk, k = 2)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_identical(plot(f), f)
  expect_identical(plot(g), g)
})
