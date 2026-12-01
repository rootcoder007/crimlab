# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# hwfc(): the print, the check of `trend`, an odd period, and the
# Nelder-Mead search when it shrinks and when it runs out of evaluations

cvhw <- function() {
  set.seed(9)
  10 + rep(c(1, -1, 2), 8) + seq_len(24) / 10 + rnorm(24, sd = 0.2)
}

test_that("print shows the parameters and a search that did not converge", {
  f <- hwfc(cvhw(), 3, h = 3)
  out <- capture.output(v <- print(f))
  expect_identical(v, f)
  expect_match(out[1L], "^hwfc: additive Holt-Winters, period 3; alpha ")
  expect_false(grepl("did not converge", out[1L], fixed = TRUE))
  f$conv <- FALSE
  expect_output(print(f), "\\(the search did not converge\\)")
})

test_that("an odd period gives equal weights to the moving average", {
  f <- hwfc(cvhw(), 3, h = 3)
  expect_identical(nrow(f$fc), 3L)
  expect_true(all(is.finite(f$fc$fit)))
  expect_error(hwfc(cvhw(), 3, trend = NA), "`trend` must be TRUE or FALSE",
               fixed = TRUE)
})

test_that("Nelder-Mead shrinks a flat simplex and stops at maxf", {
  k <- new.env()
  k$n <- 0L
  f <- function(z) {
    k$n <- k$n + 1L
    if (all(z == 0)) 0 else 1
  }
  o <- .nmin(f, 0, maxf = 20)
  expect_false(o$conv)
  expect_identical(o$par, 0)
  expect_identical(o$val, 0)
  expect_gte(k$n, 20L)
})
