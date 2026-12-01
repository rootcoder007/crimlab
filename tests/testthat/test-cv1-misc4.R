# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# bbxerr(), betaw(), dnnfit(), fcroll(), flgcmp(), lossim() and losjnt():
# the forms of the inputs, the checks and the prints not reached elsewhere

test_that("bbxerr() takes 0/1 truth and factors, drops missing rows", {
  tr <- c(1, 1, 1, 0, 0, 0, 1, 0)
  cl <- factor(c("id", "id", "excl", "excl", "excl", "id", "id", NA))
  ex <- factor(c("a", "b", "a", "b", "a", "b", "a", "b"))
  r <- bbxerr(tr, cl, ex, narm = TRUE)
  s <- bbxerr(tr[-8L] == 1, as.character(cl[-8L]), as.character(ex[-8L]))
  expect_identical(r$rate, s$rate)
  expect_error(bbxerr(tr[-8L], cl[-8L], level = 1),
               "`level` must be in (0, 1)", fixed = TRUE)
})

test_that("betaw() checks counts and dosages", {
  cnt <- data.frame(pop = rep(c("P1", "P2"), each = 2), locus = "L",
                    allele = rep(c("a", "b"), 2), n = c(3, 2, 1, 4))
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(betaw(replace(cnt, "n", list(c(3, 2.5, 1, 4)))),
    "`cnt$n` must be whole numbers from 0")
  b <- rbind(cnt, data.frame(pop = c("P1", "P2"), locus = "M",
                             allele = "a", n = c(4, 0)))
  e(betaw(b), "marker M is typed in fewer than two populations")
  x <- data.frame(s1 = c(0, 1, 2, 1), s2 = c(2, 2, 0, 1))
  expect_identical(betaw(dose = x), betaw(dose = as.matrix(x)))
  e(betaw(dose = matrix(1, 1, 2)),
    "`dose` must be a numeric matrix, two rows or more")
  e(betaw(dose = cbind(c(1, NA), c(NA, 2)), narm = TRUE),
    "every SNP has a missing dosage")
})

test_that("dnnfit() needs two classes, takes weights as a list, prints", {
  set.seed(2)
  x <- matrix(rnorm(60), 30)
  y <- x[, 1] + rnorm(30, sd = 0.1)
  expect_error(dnnfit(x, rep(c("a", "b", "c"), 10), fam = "binomial"),
               "`y` must have two classes", fixed = TRUE)
  f <- dnnfit(x, y, size = 2, maxit = 2000, newx = x[1:3, ])
  g <- dnnfit(x, y, size = 2, maxit = 0, wts = as.list(f$wts))
  expect_length(f$pred, 3L)
  expect_length(g$wts, length(f$wts))
  expect_warning(h <- dnnfit(x, y, size = 2, maxit = 1),
                 "dnnfit: no convergence in 1 iterations", fixed = TRUE)
  expect_output(print(h), "after .* gradients \\(no convergence\\)$")
  out <- capture.output(print(f))
  expect_false(grepl("no convergence", out, fixed = TRUE))
})

test_that("fcroll() prints, and starts Holt-Winters after two periods", {
  set.seed(5)
  y <- 10 + rep(c(1, -1, 2, 0), 10) + rnorm(40, sd = 0.2)
  r <- fcroll(y, per = 4, h = 2, mthd = "hw")
  expect_identical(r$orig[1L], 10)
  out <- capture.output(v <- print(r))
  expect_identical(v, r)
  expect_match(out[1L], "^fcroll: [0-9]+ origins, period 4$")
})

test_that("flgcmp() checks one outcome and the extra scores", {
  set.seed(1)
  a <- runif(20)
  b <- runif(20)
  y <- rbinom(20, 1, 0.5)
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(flgcmp(a, b, cbind(u = y, v = y)), "`y` must be one outcome")
  e(flgcmp(a, b, y, more = data.frame(m = letters[1:20])),
    "`more` must be numbers, one column per score")
  e(flgcmp(a, b, y, more = replace(a, 1L, Inf)), "`more` must be finite")
  r <- flgcmp(a, b, y, top = 0.5, more = data.frame(m = a + b))
  s <- flgcmp(a, b, y, top = 0.5, more = a + b)
  expect_identical(r$tab, s$tab)
})

test_that("lossim and losjnt print; the joint plot of every voter", {
  s <- lossim(nind = 100, nobj = 6, seed = 3)
  out <- capture.output(v <- print(s))
  expect_identical(v, s)
  expect_identical(out, capture.output(print(round(s$tab, 3))))
  set.seed(1)
  C <- cbind(cos(1:6), sin(1:6)) * 2
  V <- matrix(rnorm(200), 100)
  D <- sqrt(outer(V[, 1], C[, 1], "-")^2 + outer(V[, 2], C[, 2], "-")^2)
  R <- round(100 - 25 * D + matrix(rnorm(600, 0, 5), 100))
  j <- losjnt(R, vote = apply(D[, 1:3], 1, which.min))
  expect_output(print(j), "^Correct predictions: [0-9.]+%")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(plot(j, which = "joint"))
})
