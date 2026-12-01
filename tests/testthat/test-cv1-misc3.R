# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# cfrst(), erlpri(), erlq(), cclab(), the data checks of R/dsc.R and
# gamfit(): the prints and plots and the checks not reached elsewhere

cvcf <- function(n = 200) {
  set.seed(3)
  x <- matrix(rnorm(n * 3), n)
  d <- rbinom(n, 1, 0.5)
  tau <- 1 + (x[, 2] > 0)
  list(x = x, d = d, y = x[, 1] + d * tau + rnorm(n),
       m = x[, 1] + 0.5 * tau, tau = tau)
}

test_that("print.cfrst names the causal and the regression forest", {
  z <- cvcf()
  fo <- rep(1:2, length.out = 200)
  a <- cfrst(z$y, z$d, z$x, fo, m = z$m, ps = 0.5, ntree = 20)
  out <- capture.output(v <- print(a))
  expect_identical(v, a)
  expect_identical(out[1L], "cfrst: causal forest, 200 rows in 2 folds")
  g <- cbind(0, z$tau + rnorm(200))
  s <- cfrst(x = z$x, fold = fo, score = g, ntree = 20)
  expect_output(print(s), "^cfrst: doubly robust regression forest, ")
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(cfrst(z$y, z$d, z$x, fo, m = z$m, ps = 0.5, imb = 0.5),
    "`imb` must be at least 0 and below 0.5")
  e(cfrst(z$y, z$d, z$x, fo, m = z$m, ps = 0.5, trim = 0.5),
    "`trim` must be at least 0 and below 0.5")
})

test_that("erlpri() needs a positive total and prints its table", {
  expect_error(erlpri(c(0, 0), 1, 2), "`lam` must have a positive total",
               fixed = TRUE)
  r <- erlpri(c(hi = 2, lo = 3), 1, 7)
  out <- capture.output(v <- print(r))
  expect_identical(v, r)
  expect_match(out[1L], "^erlpri: non-preemptive priority, P\\(wait\\) = ")
})

test_that("print.erlq counts one period or several", {
  one <- erlq(10, 1, 12)
  out <- capture.output(v <- print(one))
  expect_identical(v, one)
  expect_match(out[1L], "^erlq: Erlang C, 1 period; service level within ")
  two <- erlq(c(10, 11), 1, 13)
  expect_match(capture.output(print(two))[1L], ", 2 periods; ")
})

test_that("plot.cclab draws the labels, with and without regions", {
  b <- matrix(FALSE, 6, 6)
  b[1:2, 1:2] <- TRUE
  b[5:6, 4:6] <- TRUE
  r <- cclab(b)
  z <- cclab(matrix(FALSE, 4, 4))
  expect_identical(nrow(z$reg), 0L)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_identical(plot(r), r)
  expect_identical(plot(z), z)
})

test_that("the data checks name what they were given", {
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(.dfnm(NULL, "f"), "`data` must be a data frame, not NULL")
  e(.dfnm(list(a = 1), "f"), "`data` must be a data frame, not list")
  e(.ckn(factor("a"), "k", "f", integer = TRUE),
    "`k` must be a whole number, not a factor")
  e(.ckn(TRUE, "k", "f"), "`k` must be a number, not TRUE")
  e(.ckn(TRUE, "k", "f", integer = TRUE), "`k` must be a whole number, not")
  set.seed(5)
  d <- data.frame(a = rnorm(30), b = rnorm(30))
  m <- mahaoutl(d, robust = FALSE)
  expect_output(expect_invisible(print(m)), "Mahalanobis outliers \\(class")
  expect_output(print(mahaoutl(d)), "Mahalanobis outliers \\(robust\\)")
})

test_that("gamfit() checks y, w and the basis; plots one or two terms", {
  set.seed(16)
  x <- cbind(a = runif(60), b = runif(60))
  y <- sin(2 * pi * x[, 1]) + x[, 2]^2 + rnorm(60, sd = 0.3)
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(gamfit(x, y[-1L]), "`y` must have one value per row of `x`, 60")
  e(gamfit(x, y, fam = "poisson"), "`y` must be counts, whole numbers from 0")
  e(gamfit(x, y, w = rep(1, 5)), "`w` must have one value per row of `x`, 60")
  e(gamfit(x, y, nseg = 40), "`x` needs more rows than basis columns, 85")
  f <- gamfit(x, y, nseg = 5, w = rep(2, 60))
  g <- gamfit(x[, 1L, drop = FALSE], y, nseg = 5)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(plot(f))
  expect_no_error(plot(g))
})
