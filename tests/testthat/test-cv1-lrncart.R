# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# cartr(): surrogates given as TRUE, rows with a missing outcome dropped
# with their weights and folds, the print of a category split, and the
# checks of `y` and `loss`

cvct <- function() {
  set.seed(3)
  n <- 120
  df <- data.frame(a = round(rnorm(n), 3),
                   g = factor(sample(c("p", "q", "r"), n, TRUE)))
  y <- ifelse((df$g == "q") + rnorm(n, sd = 0.3) > 0.5, "hi", "lo")
  list(df = df, y = y)
}

test_that("sur = TRUE is five surrogates; a missing y drops its row", {
  d <- cvct()
  f <- cartr(d$df, d$y, sur = TRUE)
  g <- cartr(d$df, d$y, sur = 5)
  expect_identical(f$mdl, g$mdl)
  y <- d$y
  y[1:3] <- NA
  w <- rep(1, 120)
  fo <- rep(1:5, 24)
  expect_message(h <- cartr(d$df, y, w = w, fold = fo, sur = 5),
                 "cartr: 3 row(s) with a missing `y` dropped", fixed = TRUE)
  k <- cartr(d$df[-(1:3), ], d$y[-(1:3)], w = w[-(1:3)], fold = fo[-(1:3)],
             sur = 5)
  expect_identical(h$mdl, k$mdl)
})

test_that("print writes both sides of a category split", {
  d <- cvct()
  f <- cartr(d$df, d$y)
  out <- capture.output(v <- print(f))
  expect_identical(v, f)
  expect_true(any(grepl("[0-9]) g in \\{q\\}", out)))
  expect_true(any(grepl("[0-9]) g not in \\{q\\}", out)))
})

test_that("cartr() refuses a numeric y of another length and a bad loss", {
  d <- cvct()
  expect_error(cartr(d$df, 1:5),
               "`y` must have one value per row of `x`, 120", fixed = TRUE)
  expect_error(cartr(d$df, d$y, loss = matrix(1, 3, 3)),
               "`loss` must be a 2 x 2 matrix of finite numbers", fixed = TRUE)
  L <- matrix(c(0, 1, 5, 0), 2, dimnames = list(c("a", "b"), c("a", "b")))
  expect_error(cartr(d$df, d$y, loss = L),
               "the row and column names of `loss` must both be the classes",
               fixed = TRUE)
  L <- matrix(c(0, 1, 5, 0), 2,
              dimnames = list(c("lo", "hi"), c("lo", "hi")))
  a <- cartr(d$df, d$y, loss = L)
  b <- cartr(d$df, d$y, loss = L[2:1, 2:1])
  expect_identical(a$mdl, b$mdl)
})
