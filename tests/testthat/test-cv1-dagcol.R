# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# dagcol(): the print of an adjustment set and of the minimal sets found,
# and the limits on back-door paths and candidate sets

test_that("print shows open paths, descendants of x and the sets found", {
  r <- dagcol(c("z", "x", "z", "x"), c("x", "y", "y", "m"), x = "x", y = "y",
              adj = "m")
  expect_false(r$valid)
  out <- capture.output(v <- print(r))
  expect_identical(v, r)
  expect_true("adjustment set: valid FALSE" %in% out)
  expect_true("  open: x <- z -> y" %in% out)
  expect_true("  descendants of x: m" %in% out)
  s <- dagcol(c("z", "x", "z"), c("x", "y", "y"), x = "x", y = "y",
              find = TRUE)
  out <- capture.output(print(s))
  expect_true("minimal valid sets: 1 " %in% out)
  expect_true("  {z}" %in% out)
})

test_that("more than 10000 back-door paths are refused", {
  n <- paste0("v", 1:9)
  e <- t(utils::combn(9, 2))
  expect_error(dagcol(n[e[, 1L]], n[e[, 2L]], x = "v8", y = "v9",
                      adj = "v1"),
               "the graph has more than 10000 back-door paths", fixed = TRUE)
})

test_that("more than 100000 candidate sets are refused", {
  fr <- c("x", paste0("u", 1:20))
  to <- c("y", paste0("w", 1:20))
  expect_error(dagcol(fr, to, x = "x", y = "y", find = TRUE, maxk = 4),
               "more than 100000 candidate sets: lower `maxk`", fixed = TRUE)
})
