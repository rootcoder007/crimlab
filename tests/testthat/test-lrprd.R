# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# lrprd() and lrmdl(): the models of cartr(), sgbst(), svmfit(), mlpfit(),
# poltr() and ctrhon() in their portable form, read back exactly and
# forecast from as predict() forecasts, and against the formulas of the
# help page computed here from the model's own numbers

lpx <- function() {
  set.seed(5)
  x <- matrix(round(rnorm(360), 3), 120)
  list(x = x, yc = ifelse(x[, 1] - x[, 2] + rnorm(120, sd = 0.5) > 0, "a", "b"),
       yr = round(x[, 1] + 2 * (x[, 3] > 0) + rnorm(120, sd = 0.3), 3),
       d = rbinom(120, 1, 0.5))
}

# every type: lrprd() on the model, its JSON and the JSON read back is
# predict() to the last bit; the JSON written again is the same text
same <- function(f, nd, tys = list(NULL)) {
  j <- lrmdl(f)
  o <- lrmdl(j)
  expect_s3_class(o, class(f))
  expect_identical(lrmdl(o), j)
  for (ty in tys) {
    want <- if (is.null(ty)) predict(f, nd) else predict(f, nd, ty)
    expect_identical(lrprd(f, nd, ty)$pred, want)
    expect_identical(lrprd(j, nd, ty)$pred, want)
    expect_identical(lrprd(o$mdl, nd, ty)$pred, want)
    expect_identical(if (is.null(ty)) predict(o, nd) else predict(o, nd, ty),
                     want)
  }
}

test_that("each learner's model reads back and forecasts as predict()", {
  d <- lpx()
  nd <- d$x[1:15, ]
  same(cartr(d$x, d$yc, cp = 0.001), nd, list(NULL, "prob", "node"))
  same(cartr(d$x, d$yr), nd, list(NULL, "node"))
  same(sgbst(d$x, d$yc, ntree = 15), nd, list(NULL, "link", "class"))
  for (fm in c("gaussian", "poisson", "laplace", "quantile")) {
    y <- if (fm == "poisson") round(exp(d$yr / 3)) else d$yr
    same(sgbst(d$x, y, fam = fm, ntree = 8), nd, list(NULL, "link"))
  }
  same(sgbst(d$x, d$yc, fam = "adaboost", ntree = 8), nd)
  same(svmfit(d$x, d$yc), nd, list(NULL, "dec"))
  same(suppressWarnings(mlpfit(d$x, d$yc, fam = "binomial", size = 3)), nd,
       list(NULL, "class"))
  same(suppressWarnings(mlpfit(d$x, d$yr, size = 2)), nd)
  same(poltr(d$x, d$yr, d$d, m1 = 0, m0 = 0, ps = 0.5), nd)
  same(ctrhon(d$x, d$yr, d$d, m1 = 0, m0 = 0, ps = 0.5, depth = 2,
              minnode = 10), nd)
  f <- tempfile(fileext = ".json")
  on.exit(unlink(f))
  k <- svmfit(d$x, d$yc)
  expect_identical(lrmdl(k, f), f)
  expect_identical(lrprd(f, nd)$pred, predict(k, nd))
  expect_identical(lrprd(k, nd)$lev, k$lev)
  expect_null(lrprd(cartr(d$x, d$yr), nd)$lev)
})

test_that("a tree with categories forecasts from R's model", {
  set.seed(3)
  n <- 150
  df <- data.frame(a = round(rnorm(n), 3),
                   g = factor(sample(c("p", "q", "r"), n, TRUE)),
                   b = round(runif(n), 3))
  y <- ifelse(df$a + (df$g == "q") + rnorm(n, sd = 0.4) > 0.5, "hi", "lo")
  nd <- df[1:12, ]
  nd$g <- as.character(nd$g)
  nd$g[3] <- "s"
  f <- cartr(df, y, cp = 0.001)
  same(f, nd, list(NULL, "prob"))
  same(sgbst(df, y, ntree = 10, minnode = 5), nd, list(NULL, "link"))
})

test_that("the forecasts are the help page's formulas", {
  d <- lpx()
  z <- d$x[1:10, ]
  # cartr: down the tree until a leaf or a node of complexity <= cp
  f <- cartr(d$x, d$yr, cp = 0.02)
  m <- f$mdl
  at <- apply(z, 1L, function(r) {
    k <- 0L
    while (m$var[k + 1L] >= 0L && m$cmpl[k + 1L] > m$cp) {
      k <- if (r[m$var[k + 1L] + 1L] <= m$cut[k + 1L]) k + 1L else
        m$rgt[k + 1L]
    }
    k + 1L
  })
  expect_identical(lrprd(m, z)$pred, m$yval[at])
  # sgbst: F_0 plus the leaf values of every tree, then plogis
  g <- sgbst(d$x, d$yc, ntree = 6)
  m <- g$mdl
  fz <- apply(z, 1L, function(r) {
    s <- m$f0
    for (t in seq_len(length(m$off) - 1L)) {
      k <- m$off[t]
      while (m$var[k + 1L] >= 0L) {
        k <- if (r[m$var[k + 1L] + 1L] <= m$cut[k + 1L]) m$lft[k + 1L] else
          m$rgt[k + 1L]
      }
      s <- s + m$val[k + 1L]
    }
    s
  })
  expect_equal(lrprd(m, z, "link")$pred, fz, tolerance = 1e-14)
  expect_equal(lrprd(m, z)$pred, 1 / (1 + exp(-fz)), tolerance = 1e-14)
  # svmfit: sum_s beta_s exp(-gamma |x_s - x|^2) - rho
  s <- svmfit(d$x, d$yc, gamma = 0.7)
  m <- s$mdl
  dz <- apply(z, 1L, function(r) {
    sum(m$coef * exp(-m$gamma * rowSums(sweep(m$x, 2L, r)^2))) - m$rho
  })
  expect_equal(lrprd(m, z, "dec")$pred, dz, tolerance = 1e-13)
  expect_identical(as.character(lrprd(m, z)$pred),
                   m$lev[(dz > 0) + 1L])
  # mlpfit: b_u, a_u1..a_up per hidden unit, then c_0, c_1..c_h
  h <- suppressWarnings(mlpfit(d$x, d$yc, fam = "binomial", size = 2))
  m <- h$mdl
  w <- m$wts
  sg <- function(a) 1 / (1 + exp(-a))
  fz <- apply(z, 1L, function(r) {
    u <- vapply(1:2, function(k) {
      sg(w[(k - 1) * 4 + 1] + sum(w[(k - 1) * 4 + 2:4] * r))
    }, 0)
    sg(w[9] + sum(w[10:11] * u))
  })
  expect_equal(lrprd(m, z)$pred, fz, tolerance = 1e-14)
  # poltr: the action of the leaf reached
  p <- poltr(d$x, d$yr, d$d, m1 = 0, m0 = 0, ps = 0.5)
  expect_output(print(p))
  m <- p$mdl
  lf <- apply(z, 1L, function(r) {
    k <- 0L
    while (m$var[k + 1L] >= 0L) {
      k <- if (r[m$var[k + 1L] + 1L] <= m$cut[k + 1L]) m$lft[k + 1L] else
        m$rgt[k + 1L]
    }
    k + 1L
  })
  expect_identical(lrprd(m, z)$pred, m$act[lf])
})

test_that("a model that fails a check is refused before a walk", {
  d <- lpx()
  m <- cartr(d$x, d$yc)$mdl
  expect_error(lrprd(list(fmt = "x"), d$x), "must be a kept model")
  expect_error(lrprd(replace(m, "ver", 2L), d$x),
               "format version 2; this crimlab reads version 1")
  expect_error(lrprd(replace(m, "kind", "lm"), d$x), "`mdl\\$kind` must be")
  bad <- m
  bad$rgt[1L] <- 0L
  expect_error(lrprd(bad, d$x), "node 0 has a child outside its tree")
  expect_error(lrprd(replace(m, "cut", list(m$cut[-1L])), d$x),
               "`mdl\\$cut` must be \\d+ finite numbers")
  expect_error(lrprd(replace(m, "lev", list("a")), d$x),
               "`mdl\\$lev` must name no class \\(a regression tree\\)")
  expect_error(lrprd(m, d$x, "dec"), "`type` must be one of")
  g <- sgbst(d$x, d$yr, fam = "gaussian", ntree = 3)$mdl
  expect_error(lrprd(g, d$x, "class"), "is for two classes")
  expect_error(lrprd(replace(g, "ntree", 9L), d$x),
               "`mdl\\$ntree` must be whole numbers from 0 to 3")
  p <- poltr(d$x, d$yr, d$d, m1 = 0, m0 = 0, ps = 0.5)$mdl
  expect_error(lrprd(p, d$x, "class"), "`type` is not used for a poltr")
  bad <- p
  bad$act[bad$var < 0L][1L] <- 0L
  expect_error(lrprd(bad, d$x), "has no action")
  s <- svmfit(d$x, d$yc)$mdl
  expect_error(lrprd(replace(s, "x", list(s$x[-1L, ])), d$x),
               "`mdl\\$x` must be a matrix of")
  expect_error(lrprd(m, d$x[, 1:2]),
               "`newx` must be a numeric matrix with the 3 columns")
})

test_that("lrmdl() reads back each kind of model as its help says", {
  set.seed(11)
  x <- matrix(rnorm(200), 100, dimnames = list(NULL, c("a", "b")))
  yc <- ifelse(x[, 1] + rnorm(100) > 0, "yes", "no")
  yn <- x[, 1] + rnorm(100)
  own <- list(cartr = cartr(x, yc), svmfit = svmfit(x, yc),
              mlpfit = suppressWarnings(mlpfit(x, yn)))
  for (k in names(own)) {
    r <- lrmdl(lrmdl(own[[k]]))
    expect_s3_class(r, k)
    expect_identical(lrprd(r, x[1:3, ]), lrprd(own[[k]], x[1:3, ]))
  }
  fr <- rfcls(x, yc, keep = TRUE)
  expect_s3_class(lrmdl(lrmdl(fr)), "rfcls")
  port <- list(xgbst = xgbst(x, yn), dnnfit = suppressWarnings(dnnfit(x, yn)),
               svmkr = svmkr(x, yc), ldafit = ldafit(x, yc),
               knnfit = knnfit(x, yc), nbfit = nbfit(x, yc),
               qrfor = qrfor(x, yn), gamfit = gamfit(x, yn),
               rsfor = rsfor(rexp(100), rbinom(100, 1, 0.7), x, ntree = 20))
  for (k in names(port)) {
    r <- lrmdl(lrmdl(port[[k]]))
    expect_type(r, "list")
    expect_identical(r$fmt, "crimlab model")
    expect_equal(lrprd(r, x[1:3, ])$pred, lrprd(port[[k]], x[1:3, ])$pred,
                 tolerance = testthat_tolerance())
  }
})
