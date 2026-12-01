# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# cnfprd(): each argument check in its own words, coverage by group, the
# print of CV+ intervals and of sets of classes, the plot of set sizes

test_that("cnfprd() refuses each malformed argument", {
  p <- c(1, 2, 3, 4)
  y <- c(1.5, 2.5, 2.5, 4.5)
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(cnfprd(p, c(1, NA, 2, 3), p), "`ycal` must have no missing values")
  e(cnfprd(p, y, c(1, NA)), "`pnew` must be finite numbers")
  pc <- cbind(a = c(0.9, 0.2, 0.6, 0.3), b = c(0.1, 0.8, 0.4, 0.7))
  yc <- c("a", "b", "a", "b")
  e(cnfprd(pc, yc, c(0.5, 0.5)),
    "`pnew` must be a matrix with the 2 columns of `pcal`")
  e(cnfprd(p, y, cbind(p, p)), "`pnew` must be a vector without `fold`")
  e(cnfprd(p, y, cbind(p, p), fold = 1:2),
    "`fold` must have one value per calibration row, 4")
  e(cnfprd(p, y, cbind(p), fold = c(1, 2, 1, 2)),
    "`pnew` must be a matrix with one column per fold, 2")
  e(cnfprd(p, y, p, newgrp = p), "`newgrp` needs `grp`")
  e(cnfprd(p, y, p, grp = 1:3, newgrp = p),
    "`grp` must have one value per calibration row, 4, none missing")
  e(cnfprd(p, y, p, grp = c(1, 1, 2, 2), newgrp = 1:3),
    "`newgrp` must have one value per new row, 4, none missing")
  e(cnfprd(unname(pc), yc, pc),
    "`pcal` must name its columns by class, each once")
  e(cnfprd(pc, yc, pc[, 2:1]),
    "`pnew` must have the columns of `pcal`, in their order")
  e(cnfprd(p, y, p, ynew = 1:3),
    "`ynew` must have one value per new row, 4, none missing")
  e(cnfprd(pc, yc, pc, ynew = c("a", "b", "c", "a")),
    "`ynew` holds a class that is not a column")
})

test_that("coverage is given overall and in each group", {
  p <- c(1, 2, 3, 4, 5, 6)
  y <- p + c(0.1, -0.2, 0.3, -0.1, 0.2, -0.3)
  g <- c("u", "u", "u", "v", "v", "v")
  r <- cnfprd(p, y, p, level = 0.5, grp = g, newgrp = g, ynew = y)
  expect_identical(r$cover$group, c("all", "u", "v"))
  expect_identical(r$cover$n, c(6, 3, 3))
  expect_identical(r$cover$cover[1L], mean(r$hit))
  expect_identical(r$cover$cover[2L], mean(r$hit[1:3]))
})

test_that("print shows CV+ intervals and sets of classes", {
  p <- c(1, 2, 3, 4)
  y <- c(1.5, 2.5, 2.5, 4.5)
  r <- cnfprd(p, y, cbind(p, p + 0.5), level = 0.5, fold = c(1, 2, 1, 2))
  expect_identical(r$type, "cvplus")
  expect_output(expect_invisible(print(r)), "CV\\+ conformal intervals")
  pc <- cbind(a = c(0.9, 0.2, 0.6, 0.3), b = c(0.1, 0.8, 0.4, 0.7))
  k <- cnfprd(pc, c("a", "b", "a", "b"), pc, level = 0.5)
  expect_output(print(k), "sets of classes")
  expect_output(print(k), "Mean set size:")
})

test_that("the plot of sets of classes is a bar plot of set sizes", {
  pc <- cbind(a = c(0.9, 0.2, 0.6, 0.3), b = c(0.1, 0.8, 0.4, 0.7))
  k <- cnfprd(pc, c("a", "b", "a", "b"), pc, level = 0.5)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_identical(plot(k), k)
  expect_invisible(plot(k))
})
