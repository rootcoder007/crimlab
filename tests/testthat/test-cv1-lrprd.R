# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# lrprd() and lrmdl(): forests and the other learners routed through,
# and each check of a kept model refused in its own words

cvx <- function() {
  set.seed(5)
  x <- matrix(round(rnorm(240), 3), 80)
  list(x = x, yc = ifelse(x[, 1] - x[, 2] > 0, "a", "b"),
       yr = round(x[, 1] + 2 * (x[, 3] > 0), 3),
       d = rbinom(80, 1, 0.5))
}

test_that("a forest goes to rfprd() and frmdl(), with or without type", {
  d <- cvx()
  f <- rfcls(d$x, factor(d$yc), ntree = 3, keep = TRUE, seed = 1)
  nd <- d$x[1:5, ]
  expect_identical(lrprd(f, nd), rfprd(f, nd))
  expect_identical(lrprd(f, nd, "vote"), rfprd(f, nd, "vote"))
  expect_identical(lrmdl(f), frmdl(f))
})

test_that("lrmdl() reads a raw model and the JSON of another learner", {
  d <- cvx()
  f <- cartr(d$x, d$yc)
  expect_identical(lrmdl(f$mdl), lrmdl(f))
  g <- ldafit(d$x, d$yc)
  m <- lrmdl(lrmdl(g))
  expect_type(m, "list")
  expect_identical(m$kind, "ldafit")
})

test_that("the head of a kept model is checked", {
  d <- cvx()
  m <- cartr(d$x, d$yc)$mdl
  e <- function(b, msg) expect_error(lrprd(b, d$x), msg, fixed = TRUE)
  e(replace(m, "p", list(c(3L, 3L))), "`mdl$p` must be one whole number")
  e(replace(m, "nm", list(c("a", "b"))), "`mdl$nm` must name the 3 columns")
})

test_that("the checks of a cartr() model refuse each field", {
  d <- cvx()
  m <- cartr(d$x, d$yc)$mdl
  e <- function(b, msg) expect_error(lrprd(b, d$x), msg, fixed = TRUE)
  e(replace(m, "lev", list(1)), "`mdl$lev` must be texts")
  e(replace(m, "cp", -1), "`mdl$cp` must not be negative")
  e(replace(m, "var", list(list())), "`mdl$var` must have a value per node")
  e(replace(m, "cat", list(m$cat[-1L])), "`mdl$cat` must have")
  e(replace(m, "xlev", "u"),
    "`mdl$xlev` must hold the levels of each of the 3 columns")
  b <- m
  b$xlev[[1L]] <- "u"
  e(b, "`mdl$xlev` must hold `mdl$ncat` levels for column 1")
  b <- m
  b$ncat[1L] <- 2L
  b$xlev[[1L]] <- c("u", "v")
  b$cat[1L] <- length(b$cs)
  e(b, "`mdl`: node 0 has a category split outside `mdl$cs`")
})

test_that("the checks of an sgbst() model refuse each field", {
  d <- cvx()
  g <- sgbst(d$x, d$yr, fam = "gaussian", ntree = 3)$mdl
  e <- function(b, msg) expect_error(lrprd(b, d$x), msg, fixed = TRUE)
  e(replace(g, "fam", "x"), "`mdl$fam` must be one of \"binomial\"")
  e(replace(g, "fam", "multinom"),
    "`mdl$lev` must name at least two classes")
  e(replace(g, "lev", list("a")), "`mdl$lev` must name no class")
  e(replace(g, "ntree", list(c(1L, 1L))),
    "`mdl$ntree` must be one whole number")
  b <- g
  b$off[length(b$off)] <- b$off[length(b$off)] + 1L
  e(b, "`mdl$off` must start at 0 and end at the number of nodes")
  b <- g
  b$off[2L] <- 0L
  e(b, "`mdl$off` must rise: every tree has a node")
})

test_that("the checks of svmfit(), mlpfit() and poltr() models", {
  d <- cvx()
  s <- svmfit(d$x, d$yc)$mdl
  e <- function(b, msg) expect_error(lrprd(b, d$x), msg, fixed = TRUE)
  e(replace(s, "gamma", 0), "`mdl$gamma` must be positive")
  e(replace(s, "coef", list(numeric(0))),
    "`mdl$coef` must have a support vector")
  e(replace(s, "coef", list(c(1, Inf))), "`mdl$coef` must be finite numbers")
  e(replace(s, "lev", list(c("a", "b", "c"))), "`mdl$lev` must name two")
  k <- suppressWarnings(mlpfit(d$x, d$yr, size = 2))$mdl
  e(replace(k, "fam", "poisson"),
    "`mdl$fam` must be \"gaussian\" or \"binomial\"")
  e(replace(k, "lev", list("a")), "`mdl$lev` must name no class")
  p <- poltr(d$x, d$yr, d$d, m1 = 0, m0 = 0, ps = 0.5)$mdl
  e(replace(p, "var", list(list())), "`mdl$var` must have a value per node")
  h <- ctrhon(d$x, d$yr, d$d, m1 = 0, m0 = 0, ps = 0.5, depth = 2,
              minnode = 10)$mdl
  e(replace(h, "est", list(h$est[-1L])),
    "numbers (null for none)")
})
