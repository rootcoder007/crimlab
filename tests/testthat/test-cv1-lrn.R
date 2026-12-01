# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# the shared learner helpers (columns, new rows, weights, folds), the
# print and outcome checks of sgbst(), and the kept models of lrn2

cvlx <- function() {
  set.seed(8)
  x <- matrix(round(rnorm(240), 3), 80)
  list(x = x, yc = ifelse(x[, 1] - x[, 2] > 0, "a", "b"),
       yr = round(x[, 1] + 2 * (x[, 3] > 0), 3))
}

test_that("columns and new rows are refused in their own words", {
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(.lrnx(matrix(numeric(0), 0, 1), "f", min = 1L),
    "at least one row and one column")
  e(.lrnx(data.frame(d = as.Date("2020-01-01") + 0:2), "f"),
    "column `d` of `x` must be numbers or categories")
  xi <- .lrnx(data.frame(a = 1:3, g = c("u", "v", "u")), "f")
  e(.lrnnew(data.frame(b = 1:2, g = c("u", "v")), xi, "f"),
    "the columns of `newx` must be those of `x`, in order: a, g")
  e(.lrnnew(data.frame(a = 1:2, g = 1:2), xi, "f"),
    "column `g` of `newx` must be categories, as in `x`")
  e(.lrnnew(data.frame(a = c("p", "q"), g = c("u", "v")), xi, "f"),
    "column `a` of `newx` must be numbers, as in `x`")
})

test_that("weights and folds are one per row", {
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(.lrnw(c(1, 1), 3L, "f"), "`w` must have one value per row of `x`, 3")
  e(.lrnw(c(1, 0, 0), 3L, "f"), "`w` must be positive in at least two rows")
  e(.lrnfold(c(1, 2), 3L, 1, rep(TRUE, 3), "f"),
    "`fold` must be one number or one fold per row of `x`, 3")
})

test_that("print.sgbst names the quantile, the splits and the CV table", {
  d <- cvlx()
  q <- sgbst(d$x, d$yr, fam = "quantile", alpha = 0.3, ntree = 5,
             nsplit = 2)
  out <- capture.output(v <- print(q))
  expect_identical(v, q)
  expect_match(out[1L], "^Stochastic gradient boosting, quantile at 0.3: ")
  expect_match(out[1L], "5 trees of 2 splits, ")
  g <- sgbst(d$x, d$yr, fam = "gaussian", ntree = 5, fold = 3)
  expect_output(print(g), "Cross-validated loss by setting")
})

test_that("sgbst() checks the classes and the length of y", {
  d <- cvlx()
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  w <- as.numeric(d$yc == "a")
  e(sgbst(d$x, d$yc, fam = "multinom", w = w, ntree = 2),
    "two classes of `y` need a row of positive weight")
  e(sgbst(d$x, d$yc, w = w, ntree = 2),
    "both classes of `y` need a row of positive weight")
  e(sgbst(d$x, 1:5, fam = "gaussian", ntree = 2),
    "`y` must have one value per row of `x`, 80")
  expect_identical(.bstinf(c(0, 0), c("a", "b")), c(a = 0, b = 0))
  expect_identical(.bstinf(c(1, 3), c("a", "b")), c(a = 25, b = 75))
})

test_that("a kept svmkr() model must name its columns", {
  d <- cvlx()
  m <- lrmdl(svmkr(d$x, factor(d$yc)))
  if (is.character(m)) m <- lrmdl(m)
  expect_error(lrprd(replace(m, "nm", list(c("a", "b"))), d$x),
               "`mdl$nm` must name the columns", fixed = TRUE)
})

test_that("the surrogates of a kept cartr() model are checked", {
  set.seed(2)
  df <- data.frame(a = round(rnorm(100), 3), b = round(rnorm(100), 3),
                   g = factor(sample(c("p", "q", "r"), 100, TRUE)))
  df$b <- df$a + round(rnorm(100, sd = 0.2), 3)
  y <- ifelse(df$a > 0, "hi", "lo")
  m <- cartr(df, y, sur = 5)$mdl
  expect_gt(m$soff[length(m$soff)], 0)
  nd <- df[1:5, ]
  expect_identical(lrprd(m, nd)$pred, predict(cartr(df, y, sur = 5), nd))
  b <- m
  b$soff[1L] <- 1L
  expect_error(lrprd(b, nd), "`mdl$soff` must rise from 0", fixed = TRUE)
  b <- m
  b$scat[1L] <- length(b$scs) + 0L
  b$svar[1L] <- 2L
  expect_error(lrprd(b, nd),
               "`mdl$scat` must place a block of levels per categorical",
               fixed = TRUE)
  # one column: no surrogate at all, the offsets all 0
  z <- cartr(df["a"], y, sur = 5)$mdl
  expect_identical(z$soff[length(z$soff)], 0L)
  expect_identical(lrprd(z, df["a"][1:5, , drop = FALSE])$pred,
                   predict(cartr(df["a"], y, sur = 5),
                           df["a"][1:5, , drop = FALSE]))
})
