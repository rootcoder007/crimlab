# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# the helpers of the judge-leniency family: argument checks in their own
# words and the edge cases of the piecewise linear helpers

test_that("the per-case checks refuse in words and accept all-NA logicals", {
  expect_identical(.j2v(c(NA, NA), "s", "f", 2L), c(NA_real_, NA_real_))
  expect_error(.j2v(c(1, Inf), "s", "f", 2L), "f: `s` must be finite.",
               fixed = TRUE)
  expect_error(.j2b(c(0, 2), "rel", "f", 2L),
               "`rel` must be 0 or 1 (or TRUE or FALSE), one per case, 2",
               fixed = TRUE)
  expect_error(.j2l(list(1, 2), "dm", "f", 2L),
               paste("`dm` must be labels (numbers, text or a factor),",
                     "one per case, 2"),
               fixed = TRUE)
})

test_that("outcomes come as a data frame or an unnamed matrix", {
  y <- .j2ym(data.frame(a = c(0, 1), b = c(1, 1)), "f", 2L)
  expect_identical(colnames(y), c("a", "b"))
  m <- .j2ym(matrix(c(0, 1, 1, 0), 2), "f", 2L)
  expect_identical(colnames(m), c("y1", "y2"))
  expect_error(.j2ym(matrix(0, 2, 2, dimnames = list(NULL, c("a", "a"))),
                     "f", 2L),
               "the columns of `y` must have distinct names", fixed = TRUE)
})

test_that("groups made with a given minimum per decision-maker", {
  set.seed(1)
  dm <- rep(1:6, each = 4)
  rel <- rep(c(1, 0, 1, 1), 6) == 1
  g <- .j2grp(NULL, dm, rel, rep(1L, 24), rep(1, 24), 2, 3, "f")
  expect_true(g$made)
  expect_identical(g$lev, c("1", "2"))
  expect_error(.j2grp(NULL, dm, rel, rep(1L, 24), rep(1, 24), 2, 1, "f"),
               "minj")
})

test_that("the interval helpers give NA or the end values at the edges", {
  b <- rbind(c(1, NA, NA), c(1, 2, 3))
  ci <- .j2ci(b, 0.5)
  expect_identical(ci[1L, ], c(NA_real_, NA_real_))
  expect_equal(ci[2L, ], c(1.5, 2.5))
  xs <- c(0, 1, 2)
  expect_identical(.j2at(xs, c(5, 6, 7), 3), NA_real_)
  expect_identical(.j2at(xs, c(5, 6, 7), 2), 7)
  expect_identical(.j2inv(xs, c(3, 2, 1), 0), NA_real_)
  expect_identical(.j2inv(xs, c(3, 2, 2), 2), 1)
  expect_identical(.j2inv(xs, c(3, 3, 1), 3), 0)
  expect_identical(.j2inv(c(0, 1, 2), c(3, 3, 3), 3.5), 0)
  expect_error(.j2in("f", c(0, 1), c(1, 1), c(1, 2), "s", NULL, NULL, NULL,
                     c(0, 0), FALSE, 2, NULL),
               "`w` must have a positive total", fixed = TRUE)
  expect_identical(.j2auc(c(1, 2), c(1, 1)), NaN)
  expect_identical(.j2last(xs, c(2, 3, 4), 1), NA_real_)
  expect_identical(.j2last(xs, c(0, 1, 2), 5), 2)
})
