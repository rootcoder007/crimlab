# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# R/apx2.R and gelbd(): the print of hetfx() by split fits, year-month
# strata and a day column that is not dates in ccross(), the knots of six
# and seven, the median background of smkiv(), and gelbd()'s checks and
# bootstrap with and without clusters

test_that("print.hetfx names interactions or separate fits", {
  set.seed(8)
  d <- expand.grid(day = 1:30, area = 1:20)
  d$poor <- ifelse(d$area <= 10, "poor", "rich")
  d$pm <- rnorm(nrow(d), 20, 5)
  d$crimes <- rpois(nrow(d), exp(0.5 + 0.04 * d$pm * (d$poor == "poor")))
  h <- hetfx(d, "pm", "poor", y = "crimes", x = "pm", fe = c("area", "day"))
  expect_output(expect_invisible(print(h)), "\\(interactions\\)")
  s <- hetfx(d, "pm", "poor", how = "split", y = "crimes", x = "pm",
             fe = c("area", "day"))
  expect_output(print(s), "^hetfx: the effect by level \\(separate fits\\)")
})

test_that("ccross() takes year-month strata and refuses date-times", {
  set.seed(9)
  d <- expand.grid(day = as.Date("2023-01-01") + 0:364, area = 1:4)
  d$pm <- rnorm(nrow(d), 15, 4)
  d$crimes <- rpois(nrow(d), exp(1 + 0.02 * d$pm))
  r <- ccross(d, "crimes", "area", "day", strat = "ym", x = "pm")
  d$s <- paste(d$area, format(d$day, "%Y-%m"))
  d$ym <- format(d$day, "%Y-%m")
  h <- ppmlfe(d, "crimes", "pm", fe = "s", clus = "ym")
  expect_equal(r$coef$est, h$coef$est, tolerance = 1e-10)
  d$day <- as.POSIXct(d$day)
  expect_error(ccross(d, "crimes", "area", "day", x = "pm"),
               "column `day` must hold dates", fixed = TRUE)
})

test_that("the knots of six and seven are at their fixed quantiles", {
  x <- 0:1000
  expect_identical(.axknots(x, 6), c(50, 230, 410, 590, 770, 950))
  expect_equal(.axknots(x, 7),
               c(25, 183.3, 341.7, 500, 658.3, 816.7, 975))
})

test_that("smkiv() takes the median of the smoke-free days", {
  d <- data.frame(place = "a", day = as.Date("2024-07-01") + 0:5,
                  plume = c(0, 0, 0, 1, 1, 0), pm = c(5, 6, 9, 20, 6, 6))
  m <- smkiv(d, "plume", "place", "day", pm = "pm", adj = "own",
             cf = "median")
  expect_identical(m$bg, rep(6, 6))
  expect_identical(m$spm[4L], 14)
  a <- smkiv(d, "plume", "place", "day", pm = "pm", adj = "own")
  expect_identical(a$bg, rep(mean(c(5, 6, 9, 6)), 6))
})

test_that("gelbd() refuses empty data and blocks; bootstraps clusters", {
  gy <- c(1, 0, 1, 1, 0, 1, 1, 1, 0, 1)
  ga <- c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1)
  gx <- data.frame(x1 = c(0, 0, 1, 1, 0, 1, 2, 2, 1, 2),
                   x2 = c(1, 0, 0, 1, 0, 0, 1, 1, 0, 1))
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(gelbd(numeric(0), ga, gx), "`y` must have at least one value")
  e(gelbd(gy, ga, gx[, 0L]), "`x` must have at least one column")
  e(gelbd(gy, ga, gx, blocks = list("x1")),
    "`blocks` must be a named list of column names of `x`")
  e(gelbd(gy, ga, gx, blocks = list(a = "x9")),
    "`blocks` names no column `x9` of `x`")
  a <- gelbd(gy, ga, gx, nboot = 5, seed = 1)
  b <- gelbd(gy, ga, gx, nboot = 5, seed = 1, clus = rep(1:5, 2))
  expect_identical(a$vce, "boot")
  expect_identical(b$vce, "boot")
  expect_identical(a$gap$full, b$gap$full)
  expect_false(identical(a$gap$fullse, b$gap$fullse))
})
