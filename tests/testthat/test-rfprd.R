# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# rfprd() and frmdl(): the kept forests of rfor() and rfcls() in their
# portable form, read back exactly and forecast from in every language

rfx <- function() {
  set.seed(7)
  x <- matrix(round(rnorm(240), 3), 80)
  y <- x[, 1] + 2 * (x[, 3] > 0) + rnorm(80, sd = 0.3)
  list(x = x, y = y)
}

test_that("a kept rfor forest reads back from JSON to the last bit", {
  d <- rfx()
  for (hon in c(FALSE, TRUE)) {
    k <- rfor(d$x, d$y, ntree = 15, hon = hon, seed = 3, keep = TRUE)
    expect_identical(names(k$mdl)[1:4], c("fmt", "ver", "kind", "p"))
    j <- frmdl(k)
    o <- frmdl(j)
    expect_s3_class(o, "rfor")
    expect_identical(o$mdl$cut, k$mdl$cut)
    expect_identical(o$mdl$val, k$mdl$val)
    expect_identical(predict(o, d$x), predict(k, d$x))
    expect_identical(rfprd(j, d$x)$pred, k$pred)
    expect_identical(rfprd(k, d$x[1:5, ])$pred, predict(k, d$x[1:5, ]))
    # the text written again is the same text
    expect_identical(frmdl(o), j)
  }
  f <- tempfile(fileext = ".json")
  on.exit(unlink(f))
  k <- rfor(d$x, d$y, ntree = 4, keep = TRUE)
  expect_identical(frmdl(k, f), f)
  expect_identical(rfprd(f, d$x)$pred, k$pred)
})

test_that("an rfcls forest with categories reads back and forecasts", {
  set.seed(3)
  n <- 120
  df <- data.frame(a = round(rnorm(n), 3),
                   g = factor(sample(c("p", "q", "r"), n, TRUE)),
                   b = round(runif(n), 3))
  y <- ifelse(df$a + (df$g == "q") + rnorm(n, sd = 0.4) > 0.5, "hi", "lo")
  k <- rfcls(df, y, ntree = 12, mtry = 2, keep = TRUE, seed = 5)
  o <- frmdl(frmdl(k))
  expect_s3_class(o, "rfcls")
  nd <- df[1:9, ]
  nd$g[2] <- NA
  nd <- nd[-2, ]
  for (ty in c("class", "vote", "clogit")) {
    expect_identical(predict(o, nd, ty), predict(k, nd, ty))
    expect_identical(rfprd(k, nd, ty)$pred, predict(k, nd, ty))
  }
  expect_identical(rfprd(k, nd)$lev, k$lev)
})

test_that("the vote shares are the leaves' classes counted by definition", {
  set.seed(11)
  x <- matrix(round(rnorm(150), 3), 50)
  y <- ifelse(x[, 1] > x[, 2], "a", "b")
  k <- rfcls(x, y, ntree = 7, keep = TRUE, seed = 2)
  m <- k$mdl
  walk <- function(z) {
    v <- numeric(length(m$lev))
    for (t in seq_len(length(m$off) - 1L)) {
      at <- m$off[t]
      while (m$var[at + 1L] >= 0L) {
        at <- if (z[m$var[at + 1L] + 1L] <= m$cut[at + 1L]) at + 1L else
          m$rgt[at + 1L]
      }
      v[m$lc[at + 1L] + 1L] <- v[m$lc[at + 1L] + 1L] + 1
    }
    v / (length(m$off) - 1L)
  }
  ref <- t(apply(x[1:10, ], 1L, walk))
  expect_equal(unname(rfprd(k, x[1:10, ], "vote")$pred), ref,
               tolerance = 0)
})

test_that("a model that fails a check is refused before a walk", {
  d <- rfx()
  k <- rfor(d$x, d$y, ntree = 3, keep = TRUE)
  m <- k$mdl
  expect_error(rfprd(list(a = 1), d$x), "rfprd: `mdl` must be a kept forest")
  expect_error(rfprd(rfor(d$x, d$y, ntree = 2), d$x),
               "the forest was not kept")
  b <- m
  b$ver <- 2L
  expect_error(rfprd(b, d$x), "format version 2; this crimlab reads version 1")
  b <- m
  s <- which(b$var >= 0L)[1L]
  b$lft[s] <- s - 1L
  expect_error(rfprd(b, d$x), sprintf("node %d has a child outside", s - 1L))
  b <- m
  b$var[1L] <- 3L
  expect_error(rfprd(b, d$x), "`mdl\\$var` must be whole numbers from -1 to 2")
  b <- m
  b$off[2L] <- b$off[1L]
  expect_error(rfprd(b, d$x), "must rise")
  expect_error(frmdl("{\"fmt\": 1}"), "frmdl: `mdl` must be a kept forest")
  expect_error(rfprd(k, d$x[, 1:2]), "the 3 columns")
})
