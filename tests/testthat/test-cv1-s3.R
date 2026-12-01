# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# mlpfit(), knnsm(), gmmubm(), fluidq(), ewacc(), cmcnt(), alfreq(),
# marsfit(), svmfit(), the kernel models of lrprd(), ldafit(), krrfit()
# and jackcl(): checks, branches and print arms not reached elsewhere

cv3 <- function() {
  set.seed(5)
  x <- matrix(round(rnorm(240), 3), 80)
  list(x = x, yr = round(x[, 1] + 2 * (x[, 3] > 0), 3),
       yc = ifelse(x[, 1] - x[, 2] > 0, "a", "b"))
}

test_that("mlpfit() checks wts and y; prints with and without convergence", {
  d <- cv3()
  expect_error(mlpfit(d$x, d$yr, size = 2, wts = 1:3),
               "`wts` must have 11 values", fixed = TRUE)
  expect_error(mlpfit(d$x, d$yr[-1], size = 2),
               "`y` must have one value per row of `x`, 80", fixed = TRUE)
  m <- suppressWarnings(mlpfit(d$x, d$yr, size = 2, maxit = 1))
  expect_false(m$conv)
  expect_output(print(m), "(no convergence)", fixed = TRUE)
  m <- mlpfit(d$x[, 1, drop = FALSE], d$x[, 1], size = 1, decay = 0.1)
  expect_true(m$conv)
  expect_output(print(m), "iterations$")
})

test_that("knnsm() takes a data frame; its plot wants one predictor", {
  d <- cv3()
  expect_equal(knnsm(data.frame(a = d$x[, 1]), d$yr, k = 5),
               knnsm(d$x[, 1], d$yr, k = 5), ignore_attr = TRUE)
  s <- knnsm(d$x[, 1:2], d$yr, k = 5)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_error(plot(s), "plot: one predictor only", fixed = TRUE)
})

test_that("gmmubm() takes data frames, vectors and no seed", {
  set.seed(1)
  bg <- rbind(matrix(rnorm(400, 0), 200), matrix(rnorm(400, 3), 200))
  r <- gmmubm(as.data.frame(bg), bg[1:30, ], bg[31:50, ], g = 2, seed = 1)
  expect_identical(r, gmmubm(bg, bg[1:30, ], bg[31:50, ], g = 2, seed = 1))
  b1 <- bg[, 1]
  r1 <- gmmubm(matrix(b1), b1[1:30], b1[31:50], g = 2, seed = 1)
  expect_identical(r1, gmmubm(matrix(b1), matrix(b1[1:30]), matrix(b1[31:50]),
                          g = 2, seed = 1))
  set.seed(2)
  r2 <- gmmubm(bg, bg[1:30, ], bg[31:50, ], g = 2)
  expect_true(is.finite(r2$score[1L]))
})

test_that("fluidq(): a queue that clears at a breakpoint, none, never", {
  # one unit of queue at t = 1 drains at rate 1 over [1, 2]: exactly at 2
  f <- fluidq(c(0, 1, 2), c(2, 0), 1)
  expect_identical(f$clear, 2)
  expect_output(print(f), "clears at 2", fixed = TRUE)
  f <- fluidq(c(0, 1), 0, 1)
  expect_identical(f$mean, 0)
  f <- fluidq(c(0, 1), 2, 1)
  expect_true(is.na(f$clear))
  expect_output(print(f), "clears at -", fixed = TRUE)
})

test_that("ewacc(): no witness left; the root-found end of the interval", {
  expect_error(ewacc(c(NA, NA), 0.6, 0.1, 0.7, narm = TRUE),
               "no witnesses left", fixed = TRUE)
  r <- ewacc(rep(c(TRUE, FALSE), 50), 0.6, 0.1, 0.7)
  expect_identical(r, ewacc(rep(c(1, 0), 50), 0.6, 0.1, 0.7))
  expect_equal(.ewend(1, 0.5, function(t) (t - 0.5)^2 - 0.01), 0.6,
               tolerance = 1e-9)
})

test_that("cmcnt() skips flat and missing cells; plot with a palette", {
  set.seed(1)
  a <- matrix(rnorm(1600), 40)
  b <- a[c(3:40, 1:2), ] + matrix(rnorm(1600, 0, 0.3), 40)
  a[1:10, 1:10] <- 1
  b[11:20, 1:20] <- NA
  r <- cmcnt(a, b, cell = 10, ang = 0, maxs = 3)
  # cell (1, 1) of a is flat, cell (2, 1) of b is missing
  expect_true(all(is.na(r$cells$ccf[1:2])))
  expect_identical(r$cells$cmc[1:2], c(FALSE, FALSE))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(plot(r, pal = "grey"))
})

test_that("alfreq() refuses theta 1 and markers absent or empty", {
  prof <- data.frame(locus = "L", a1 = "a", a2 = "b")
  cnt <- data.frame(locus = "L", allele = c("a", "b", "c"),
                    n = c(20, 40, 140))
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(alfreq(prof, cnt, theta = 1), "`theta` must be below 1")
  e(alfreq(data.frame(locus = "M", a1 = "a", a2 = "b"), cnt),
    "marker M of `prof` is not in `cnt`")
  e(alfreq(prof, cnt[c(1, 1, 2), ]), "`cnt` lists an allele twice")
})

test_that("marsfit() and krrfit() take data frames, refuse text", {
  d <- cv3()
  expect_identical(marsfit(as.data.frame(d$x), d$yr)$fit,
               marsfit(d$x, d$yr)$fit)
  expect_error(marsfit(matrix("a", 3, 2), 1:3), "`x` must be numeric",
               fixed = TRUE)
  expect_identical(krrfit(as.data.frame(d$x), d$yr)$fit, krrfit(d$x, d$yr)$fit)
  expect_error(krrfit(matrix("a", 3, 2), 1:3), "`x` must be numeric",
               fixed = TRUE)
})

test_that("svmfit() with newx; refuses a class without weight", {
  d <- cv3()
  s <- svmfit(d$x, d$yc, newx = d$x[1:3, ])
  expect_identical(s$pred, svmfit(d$x, d$yc)$pred[1:3])
  expect_error(svmfit(d$x, d$yc, w = as.numeric(d$yc == "a")),
               "both classes of `y` need a row of positive weight",
               fixed = TRUE)
})

test_that("ldafit(): prior, too few rows, the quadratic print", {
  d <- cv3()
  l <- ldafit(d$x, d$yc, prior = c(a = 0.3, b = 0.7))
  expect_equal(unname(l$prior), c(0.3, 0.7))
  expect_error(ldafit(d$x[1:2, ], d$yc[1:2]),
               "`x` needs more rows than classes", fixed = TRUE)
  expect_output(print(ldafit(d$x, d$yc, type = "qda")),
                "Quadratic discriminant analysis: 2 classes")
})

test_that("kernel models in lrprd(): rows as lists; unseen categories", {
  expect_identical(.l2mat(list(c(1, 2), c(3, 4))),
                   rbind(c(1, 2), c(3, 4)))
  d <- cv3()
  df <- data.frame(f = factor(rep(c("u", "v"), 40)), z = d$x[, 1])
  j <- lrmdl(nbfit(df, d$yc))
  expect_error(lrprd(j, data.frame(f = factor("w"), z = 0)),
               "`newx` holds a category not seen in `x`", fixed = TRUE)
  expect_identical(levels(lrprd(j, df[1:2, ])$pred), c("a", "b"))
})

test_that("jackcl() refuses a non-square matrix and a transient node", {
  expect_error(jackcl(matrix(1, 2, 3), 1, n = 2),
               "`rt` must be a square matrix", fixed = TRUE)
  # node 3 is never entered: the balance equations solve (rcond is not
  # small) but give it no weight
  rt <- rbind(c(0.5, 0.5, 0), c(1, 0, 0), c(1, 0, 0))
  a <- t(diag(3) - rt)
  a[1, ] <- c(1, 0, 0)
  expect_gt(rcond(a), 1e-12)
  expect_error(jackcl(rt, 1, n = 2),
               "`rt` must let every node reach every other", fixed = TRUE)
})
