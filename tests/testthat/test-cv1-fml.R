# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# the helpers shared by gelbd(), medpth(), cfair() and the others:
# labels, reference groups, numeric matrices and collinear columns

test_that("labels from a list are the intersections of its columns", {
  f <- .fmlab(list(a = c("p", "q", "p"), b = c(1, 1, 2)), 3L, "g", "f")
  expect_identical(as.character(f), c("p:1", "q:1", "p:2"))
  expect_error(.fmlab(data.frame(a = 1:3)[, 0L, drop = FALSE], 3L, "g", "f"),
               "f: `g` must hold at least one column.", fixed = TRUE)
  expect_error(.fmlab(c(1i, 2i, 3i), 3L, "g", "f"),
               "`g` must be labels (text, numbers or a factor)", fixed = TRUE)
})

test_that("a reference group is one label or a position", {
  expect_error(.fmref(c("a", "b"), c("a", "b"), "ref", "f"),
               "`ref` must be one label or position", fixed = TRUE)
  expect_identical(.fmref(2, c("a", "b"), "ref", "f"), 2L)
  expect_identical(.fmref("b", c("a", "b"), "ref", "f"), 2L)
})

test_that("numbers have one value per row", {
  expect_error(.fmnum(1:2, 3L, "w", "f"),
               "`w` must have one value per row (3), not 2", fixed = TRUE)
})

test_that("a numeric matrix from a data frame, refusing other columns", {
  expect_error(.fmmat(list(1, 2), 2L, "x", "f"),
               "`x` must be a vector, a matrix or a data frame", fixed = TRUE)
  expect_error(.fmmat(data.frame(a = c("u", "v")), 2L, "x", "f"),
               "`x`: column `a` must be numeric", fixed = TRUE)
  m <- .fmmat(data.frame(a = 1:2)[, 0L, drop = FALSE], 2L, "x", "f")
  expect_identical(dim(m), c(2L, 0L))
  expect_identical(attr(m, "var"), character(0))
  k <- .fmmat(matrix(1:4, 2), 2L, "x", "f")
  expect_identical(colnames(k), c("V1", "V2"))
})

test_that("collinear columns are named, one or several", {
  X <- cbind(a = 1:4, b = 2 * (1:4), c = 1)
  expect_error(.fmols(c(1, 3, 2, 4), X[, 1:2], rep(1, 4), "f"),
               "the column `b` is collinear with the others: drop it",
               fixed = TRUE)
  X <- cbind(a = 1:4, b = 2 * (1:4), c = 3 * (1:4))
  expect_error(.fmols(c(1, 3, 2, 4), X, rep(1, 4), "f"),
               "the columns `b`, `c` are collinear with the others: drop them",
               fixed = TRUE)
})
