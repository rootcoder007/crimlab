# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# ivtrn(): the checks of the UBM and of the recordings, the print with and
# without new recordings, the plot of one and of two dimensions

cviv <- function() {
  set.seed(11)
  list(rec = lapply(1:4, function(j) {
    matrix(rnorm(40, rep(c(j %% 3, -j %% 2), each = 20)), 20)
  }), ubm = list(w = c(0.4, 0.6), mu = rbind(c(0, 0), c(1.5, -0.5)),
                 var = rbind(c(1, 2), c(0.5, 1))))
}

test_that("ivtrn() refuses a malformed UBM and recordings", {
  d <- cviv()
  b <- d$ubm
  b$var <- b$var[1L, , drop = FALSE]
  expect_error(ivtrn(b, d$rec),
               "`ubm$mu` and `ubm$var` must be 2-row matrices of one size",
               fixed = TRUE)
  expect_error(ivtrn(d$ubm, list()),
               "`trn` must be a list of numeric matrices", fixed = TRUE)
})

test_that("print names minimum divergence and the new recordings", {
  d <- cviv()
  f <- ivtrn(d$ubm, d$rec, r = 1, maxit = 2, md = FALSE)
  out <- capture.output(v <- print(f))
  expect_identical(v, f)
  expect_identical(out[2L], "4 training recordings, 2 EM iterations")
  g <- ivtrn(d$ubm, d$rec, r = 2, maxit = 2, new = d$rec[1:2])
  expect_output(print(g),
                "2 EM iterations with minimum divergence; 2 new recordings")
})

test_that("plot draws a strip chart for one dimension, points for two", {
  d <- cviv()
  f <- ivtrn(d$ubm, d$rec, r = 1, maxit = 2)
  g <- ivtrn(d$ubm, d$rec, r = 2, maxit = 2, new = d$rec[1:2])
  h <- ivtrn(d$ubm, d$rec, r = 2, maxit = 2)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_identical(plot(f), f)
  expect_identical(plot(g), g)
  expect_invisible(plot(h))
})
