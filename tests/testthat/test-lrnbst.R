# sgbst(): F_0, trees and leaf values by hand; the training loss, the
# cross-validated path and case weights from their definitions; fitted
# values of 'gbm' 2.3.1 on the same data (hard-coded, and stored in
# ref/lrnbst.txt).

near <- function(a, b, tol) expect_lt(max(abs(a - b)), tol)

bdat <- function() {
  set.seed(11)
  n <- 200
  x <- data.frame(a = round(rnorm(n), 2), b = round(runif(n), 3),
                  g = factor(sample(letters[1:4], n, TRUE)))
  eta <- -0.3 + x$a - 1.5 * (x$b > 0.6) + 0.8 * (x$g %in% c("b", "d"))
  list(x = x, yg = round(eta + rnorm(n), 3), yb = rbinom(n, 1, plogis(eta)),
       yp = rpois(n, exp(eta / 2)), w = round(runif(n, 0.5, 2), 2))
}

# the loss of each family, from its definition
lfn <- function(fam, y, f, a = 0.5) {
  switch(fam, gaussian = (y - f)^2, binomial = -2 * (y * f - log1p(exp(f))),
         poisson = -2 * (y * f - exp(f)), laplace = abs(y - f),
         quantile = ifelse(y > f, a * (y - f), (1 - a) * (f - y)),
         adaboost = exp(-(2 * y - 1) * f))
}

test_that("sgbst: stumps by hand", {
  # binomial, y = 0,0,1,1,1: F_0 = log(3/2); residuals -0.6, 0.4; leaf
  # values -1.2 / 0.48 and 1.2 / 0.72 (Newton), times 0.1
  x <- cbind(x = 1:5)
  f <- sgbst(x, c(0, 0, 1, 1, 1), ntree = 2, bag = 1, minnode = 1)
  expect_equal(f$f0, log(1.5), tolerance = testthat_tolerance())
  near(predict(f, x, "link", ntree = 1),
       log(1.5) + 0.1 * c(-2.5, -2.5, 5 / 3, 5 / 3, 5 / 3), 1e-12)
  near(f$fit, c(-0.0613550, -0.0613550, 0.7285639, 0.7285639, 0.7285639),
       5e-8)
  near(f$pred, plogis(f$fit), 1e-15)
  expect_identical(predict(f, x, "class"),
                   factor(c(0, 0, 1, 1, 1), levels = c(0, 1)))
  # gaussian, y = 1, 2, 3, 10: F_0 = 4, residuals -3, -2, -1, 6; the cut
  # after x = 3 gains 3 * 1 / 4 * (-2 - 6)^2 = 48 against 25 after x = 2
  x <- cbind(x = 1:4)
  y <- c(1, 2, 3, 10)
  f <- sgbst(x, y, "gaussian", ntree = 1, shr = 1, bag = 1, minnode = 1)
  expect_equal(f$f0, 4, tolerance = testthat_tolerance())
  expect_equal(f$fit, c(2, 2, 2, 10), tolerance = testthat_tolerance())
  expect_equal(f$mdl$cut[1], 3.5)
  expect_equal(f$infl, c(x = 100), tolerance = testthat_tolerance())
  # laplace: F_0 the median 2.5; signs -1, -1, 1, 1 cut after x = 2; the
  # leaf medians of y - F_0, (-1.5, -0.5) and (0.5, 7.5): -1 and 4
  f <- sgbst(x, y, "laplace", ntree = 1, shr = 1, bag = 1, minnode = 1)
  expect_equal(f$f0, 2.5)
  expect_equal(f$fit, c(1.5, 1.5, 6.5, 6.5))
  # quantile at 0.25: the least y with more than a quarter of the weight
  # at or below it is 2; with weights 2, 1, 1, 1 it is 1
  f <- sgbst(x, y, "quantile", alpha = 0.25, ntree = 1, bag = 1, minnode = 1)
  expect_equal(f$f0, 2, tolerance = testthat_tolerance())
  expect_equal(sgbst(x, y, "quantile", alpha = 0.25, w = c(2, 1, 1, 1),
                     ntree = 1, bag = 1, minnode = 1)$f0, 1,
                         tolerance = testthat_tolerance())
  # poisson: F_0 = log(mean y); a leaf without counts gets -19
  f <- sgbst(x, c(0, 0, 3, 5), "poisson", ntree = 1, shr = 1, bag = 1,
             minnode = 1)
  expect_equal(f$f0, log(2), tolerance = testthat_tolerance())
  near(f$fit, c(log(2) - 19, log(2) - 19, log(4), log(4)), 1e-12)
  near(f$pred, exp(f$fit), 1e-15)
  # adaboost: F_0 = log(3/2) / 2, leaf values sum w r / sum w exp(-sF)
  x <- cbind(x = 1:5)
  f <- sgbst(x, c(0, 0, 1, 1, 1), "adaboost", ntree = 1, shr = 1, bag = 1,
             minnode = 1)
  f0 <- log(1.5) / 2
  expect_equal(f$f0, f0, tolerance = testthat_tolerance())
  near(f$fit, f0 + c(-1, -1, 1, 1, 1), 1e-12)
  near(f$pred, plogis(2 * f$fit), 1e-15)
})

test_that("sgbst: the training loss, weights and bags from definitions", {
  d <- bdat()
  for (fam in c("gaussian", "binomial", "poisson", "laplace", "quantile",
                "adaboost")) {
    y <- switch(fam, poisson = d$yp, binomial = , adaboost = d$yb, d$yg)
    f <- sgbst(d$x, y, fam, alpha = 0.3, w = d$w, ntree = 15, nsplit = 3,
               bag = 0.7, minnode = 4, seed = 3)
    for (m in c(1, 7, 15)) {
      fm <- predict(f, d$x, "link", ntree = m)
      expect_equal(f$dev[m], sum(d$w * lfn(fam, y, fm, 0.3)) / sum(d$w),
          tolerance = testthat_tolerance())
    }
    expect_equal(predict(f, d$x, "link", ntree = 0), rep(f$f0, 200),
        tolerance = testthat_tolerance())
    expect_equal(predict(f, d$x, "link"), f$fit,
        tolerance = testthat_tolerance())
    expect_equal(sum(f$infl), 100, tolerance = testthat_tolerance())
  }
  # whole weights are copies of rows (all rows in every bag)
  y <- d$yg[1:60]
  x <- d$x[1:60, ]
  k <- rep(1:3, 20)
  a <- sgbst(x, y, "gaussian", w = k, ntree = 10, nsplit = 2, bag = 1,
             minnode = 1)
  r <- rep(1:60, k)
  b <- sgbst(x[r, ], y[r], "gaussian", ntree = 10, nsplit = 2, bag = 1,
             minnode = 1)
  near(a$fit, b$fit[match(1:60, r)], 1e-12)
  # a row of weight 0 changes nothing but gets a fitted value
  w0 <- rep(1, 60)
  w0[7] <- 0
  a <- sgbst(x, y, "gaussian", w = w0, ntree = 10, bag = 1, minnode = 3)
  b <- sgbst(x[-7, ], y[-7], "gaussian", ntree = 10, bag = 1, minnode = 3)
  near(a$fit[-7], b$fit, 1e-12)
  near(a$fit[7], predict(b, x[7, ], "link"), 1e-12)
  # bags: the same seed, the same model; another seed, another model
  f <- sgbst(d$x, d$yg, "gaussian", ntree = 20, seed = 9)
  expect_identical(sgbst(d$x, d$yg, "gaussian", ntree = 20, seed = 9), f)
  expect_false(identical(sgbst(d$x, d$yg, "gaussian", ntree = 20,
                               seed = 10)$fit, f$fit))
  # with all rows in every bag the order of the rows does not matter
  o <- sample(200)
  a <- sgbst(d$x, d$yg, "gaussian", ntree = 20, nsplit = 3, bag = 1)
  b <- sgbst(d$x[o, ], d$yg[o], "gaussian", ntree = 20, nsplit = 3, bag = 1)
  near(a$fit[o], b$fit, 1e-12)
})

test_that("sgbst: the cross-validated path from its definition", {
  d <- bdat()
  fd <- rep(1:4, 50)
  f <- sgbst(d$x, d$yb, w = d$w, ntree = 30, shr = c(0.1, 0.3),
             nsplit = c(1, 2), bag = 1, minnode = 5, fold = fd)
  expect_identical(dim(f$cvpath), c(30L, 4L))
  # pair 4 (nsplit 2, shr 0.3), by refitting on the rows of the other folds
  num <- numeric(30)
  for (k in 1:4) {
    g <- sgbst(d$x[fd != k, ], d$yb[fd != k], w = d$w[fd != k], ntree = 30,
               shr = 0.3, nsplit = 2, bag = 1, minnode = 5)
    for (m in 1:30) {
      fm <- predict(g, d$x[fd == k, ], "link", ntree = m)
      num[m] <- num[m] + sum(d$w[fd == k] * lfn("binomial", d$yb[fd == k],
                                                  fm))
    }
  }
  near(f$cvpath[, 4], num / sum(d$w), 1e-12)
  m <- apply(f$cvpath, 2, which.min)
  expect_identical(f$cvtab$ntree, as.integer(m))
  b <- which.min(f$cvtab$err)
  expect_identical(c(f$nsplit, f$ntree), c(f$cvtab$nsplit[b], f$cvtab$ntree[b]))
  expect_identical(f$shr, f$cvtab$shr[b])
  # the refit is the fit with the chosen settings
  g <- sgbst(d$x, d$yb, w = d$w, ntree = f$ntree, shr = f$shr,
             nsplit = f$nsplit, bag = 1, minnode = 5)
  expect_identical(f$fit, g$fit)
  # folds dealt from the seed
  expect_identical(sgbst(d$x, d$yb, ntree = 5, fold = 3, seed = 2)$cvpath,
                   sgbst(d$x, d$yb, ntree = 5, fold = 3, seed = 2)$cvpath)
})

test_that("sgbst: gbm (hard-coded)", {
  # gbm(y ~ ., distribution, weights = w, n.trees = 20, interaction.depth
  # = 2, shrinkage = 0.2, bag.fraction = 1, n.minobsinnode = 5): initF and
  # F at rows 1, 50, 100, 150, 200. Not "poisson": here a leaf of
  # 'gbm' without counts gets -1, not the -19 of the help (its fits agree
  # before that leaf: the live test)
  d <- bdat()
  ref <- list(
    gaussian = c(-0.453232641, -1.194142698, 0.263806629, -1.114385849,
                 0.132023406, 0.884826933),
    binomial = c(-0.302939971, -1.019283479, -1.233840067, -1.019283479,
                 1.926575874, 2.300812809),
    adaboost = c(-0.151469986, -0.570538172, -0.667256024, -0.570538172,
                 1.085414267, 1.365955804),
    laplace = c(-0.489, -1.152447822, 0.036004585, -1.152447822,
                -0.241718236, 0.913482660),
    quantile = c(-1.66, -1.638051645, -0.878938124, -1.850661468,
                 -0.520688409, 0.288479888))
  for (fam in names(ref)) {
    y <- switch(fam, poisson = d$yp, binomial = , adaboost = d$yb, d$yg)
    f <- sgbst(d$x, y, fam, alpha = 0.25, w = d$w, ntree = 20, nsplit = 2,
               shr = 0.2, bag = 1, minnode = 5)
    near(c(f$f0, f$fit[c(1, 50, 100, 150, 200)]), ref[[fam]], 1e-8)
  }
})

# (20 trees: on these data 'gbm' 2.3.1 gives a poisson leaf without
# counts the value -1 at tree 25, not the -19 of the help, and the
# fits part there)
test_that("sgbst: gbm's fits", {
  # gbm() of gbm for the four families, stored in ref/lrnbst.txt by
  # the generator dev/ref/lrnbst.R
  d <- bdat()
  gb <- refget("lrnbst")
  expect_equal(c(sum(d$x$a), sum(d$yg), sum(d$w)), gb$inp,
               tolerance = 1e-12, info = "inputs changed")
  for (fam in c("gaussian", "bernoulli", "poisson", "adaboost")) {
    y <- switch(fam, poisson = d$yp, gaussian = d$yg, d$yb)
    f <- sgbst(d$x, y, if (fam == "bernoulli") "binomial" else fam,
               w = d$w, ntree = 20, nsplit = 3, bag = 1, minnode = 4)
    near(f$fit, gb[[fam]]$fit, 1e-9)
    near(f$dev, gb[[fam]]$dev, 1e-9)
  }
})

test_that("sgbst: classes, printing and refusals", {
  d <- bdat()
  yl <- factor(ifelse(d$yb == 1, "fail", "none"), levels = c("none", "fail"))
  f <- sgbst(d$x, yl, ntree = 10)
  expect_identical(f$lev, c("none", "fail"))
  expect_identical(f$fit, sgbst(d$x, d$yb, ntree = 10)$fit)
  expect_identical(levels(predict(f, d$x[1:3, ], "class")), f$lev)
  expect_output(print(f), "binomial: 10 trees of 1 split")
  pdf(NULL)
  on.exit(dev.off())
  expect_invisible(plot(f))
  expect_invisible(plot(sgbst(d$x, d$yb, ntree = 10, fold = 3)))
  expect_error(sgbst(d$x, d$yg, "gaussian", shr = c(0.1, 0.2)),
               "need `fold`")
  expect_error(sgbst(d$x, rep(1, 200)), "`y` is constant")
  expect_error(sgbst(d$x, sample(1:3, 200, TRUE)), "two classes")
  expect_error(sgbst(d$x, yl, "gaussian"), "must be numbers")
  expect_error(sgbst(d$x, -d$yp, "poisson"), "must be counts")
  expect_error(sgbst(d$x, d$yg, "quantile", alpha = 1), "strictly between")
  expect_error(sgbst(d$x, d$yb, bag = 0.001), "at least one row")
  expect_error(sgbst(d$x, d$yb, nsplit = 0), "`nsplit` must be")
  expect_error(sgbst(d$x, d$yb, shr = 0), "`shr` must be positive")
  expect_error(predict(sgbst(d$x, d$yg, "gaussian", ntree = 2), d$x,
                       "class"), "two classes")
  expect_error(predict(f, d$x, ntree = 11), "`ntree` must be")
  xn <- d$x
  xn$a[4] <- NA
  expect_error(sgbst(xn, d$yb), "column `a` has some")
})
