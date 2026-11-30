# lrncmp(): the protocol recomputed by a loop written here on given
# folds and split, a learner that records the cases it sees (no tuning or
# reported figure uses the cases it is judged on), the built-in glm
# against stats::glm() with weights, refusals.

# a stump on the first column, its cut the tuning value; the model keeps
# the identifiers (column 2) of the cases it was fitted to
spy <- function(log) {
  list(
    fit = function(x, y, w, par) {
      list(cut = par, id = x[, 2], err = sum(w * ((x[, 1] > par) != y)))
    },
    pred = function(m, newx) {
      log$calls[[length(log$calls) + 1L]] <- list(fit = m$id, new = newx[, 2])
      as.numeric(newx[, 1] > m$cut)
    },
    grid = list(-0.5, 0, 0.5), size = function(m) 1
  )
}

mkd <- function() {
  set.seed(4)
  x <- cbind(a = rnorm(60), id = 1:60)
  y <- rbinom(60, 1, plogis(2 * x[, 1]))
  list(x = x, y = y)
}

test_that("no prediction that is reported or tunes uses its own cases", {
  d <- mkd()
  log <- new.env()
  log$calls <- list()
  te <- rep(c(FALSE, TRUE), c(45, 15))
  r <- lrncmp(d$x, d$y, list(s = spy(log)), test = te, nfold = 3,
              fold = rep_len(1:3, 45))
  expect_s3_class(r, "lrncmp")
  expect_equal(r$test, 46:60, tolerance = testthat_tolerance())
  # every call predicts cases the model did not see, except the one
  # reported as `train` (the refitted model on all training cases)
  own <- vapply(log$calls, function(k) any(k$new %in% k$fit), TRUE)
  expect_equal(sum(own), 1L, tolerance = testthat_tolerance())
  k <- log$calls[own][[1]]
  expect_setequal(k$new, 1:45)
  expect_setequal(k$fit, 1:45)
  # the test cases are never in a fitted model
  expect_false(any(unlist(lapply(log$calls, `[[`, "fit")) %in% 46:60))
  expect_output(print(r), "15 test cases")
})

test_that("the figures are those of the protocol written out", {
  d <- mkd()
  x <- d$x
  y <- d$y
  te <- rep(c(FALSE, TRUE), c(45, 15))
  fo <- rep_len(1:3, 45)
  grid <- c(-0.5, 0, 0.5)
  # inner tuning: folds round robin, weighted error at 0.5, first least
  tune <- function(xx, yy, ww) {
    f <- rep_len(1:3, length(yy))
    e <- vapply(grid, function(g) {
      p <- as.numeric(xx[, 1] > g)
      sum(ww * (p != yy)) / sum(ww)
    }, 0)
    grid[which.min(e)]
  }
  for (cw in c(1, 3)) {
    w <- ifelse(y == 1, cw, 1)
    r <- lrncmp(x, y, list(s = spy(new.env())), test = te, nfold = 3,
                fold = fo, cw = cw)
    xt <- x[!te, ]
    yt <- y[!te]
    wt <- w[!te]
    g <- tune(xt, yt, wt)
    pcv <- numeric(45)
    for (k in 1:3) {
      i <- fo == k
      pcv[i] <- as.numeric(xt[i, 1] > tune(xt[!i, ], yt[!i], wt[!i]))
    }
    met <- function(p, yy) {
      pp <- outer(p[yy == 1], p[yy == 0], "-")
      c(mean(p[yy == 1]), mean(p[yy == 0]), mean((pp > 0) + (pp == 0) / 2),
        mean(p != yy))
    }
    tb <- r$tab
    expect_equal(unlist(tb[tb$set == "train", 4:7]),
                 met(as.numeric(xt[, 1] > g), yt), ignore_attr = TRUE)
    expect_equal(unlist(tb[tb$set == "cv", 4:7]), met(pcv, yt),
                 ignore_attr = TRUE)
    expect_equal(unlist(tb[tb$set == "test", 4:7]),
                 met(as.numeric(x[te, 1] > g), y[te]), ignore_attr = TRUE)
    expect_equal(tb$par[1], match(g, grid), tolerance = testthat_tolerance())
    expect_equal(tb$cw, rep(cw, 3), tolerance = testthat_tolerance())
  }
})

test_that("the built-in glm is weighted logistic regression", {
  set.seed(8)
  x <- matrix(rnorm(200 * 2), 200)
  y <- rbinom(200, 1, plogis(-0.5 + x[, 1] - x[, 2]))
  te <- rep(c(FALSE, TRUE), c(150, 50))
  r <- lrncmp(x, y, "glm", test = te, nfold = 3, cw = 2)
  f <- suppressWarnings(stats::glm(y ~ x, family = stats::binomial(),
                                   weights = ifelse(y == 1, 2, 1),
                                   subset = !te))
  p <- stats::plogis(cbind(1, x[te, ]) %*% stats::coef(f))
  pp <- outer(p[y[te] == 1], p[y[te] == 0], "-")
  tb <- r$tab[r$tab$set == "test", ]
  expect_equal(tb$auc, mean((pp > 0) + (pp == 0) / 2), tolerance = 1e-12)
  expect_equal(tb$tpr, mean(p[y[te] == 1] > 0.5), tolerance = 1e-12)
  expect_equal(tb$size, 2, tolerance = testthat_tolerance())
  expect_equal(nrow(r$tab), 3L, tolerance = testthat_tolerance())
  # the random split: the share and the seed
  r2 <- lrncmp(x, y, "glm", nfold = 3, seed = 3)
  expect_length(r2$test, round(200 / 3))
  expect_equal(lrncmp(x, y, "glm", nfold = 3, seed = 3)$tab, r2$tab,
      tolerance = testthat_tolerance())
})

test_that("lrncmp refuses in words", {
  d <- mkd()
  expect_error(lrncmp(d$x, d$y, "svm"), "learner svm is not one of")
  expect_error(lrncmp(d$x, d$y, list(a = list(fit = 1))),
               "learner a must be a list with functions")
  expect_error(lrncmp(d$x, d$y, "glm", test = 1), "strictly between 0 and 1")
  expect_error(lrncmp(d$x, d$y, "glm", test = c(TRUE, FALSE)),
               "`test` must be a share or TRUE/FALSE")
  expect_error(lrncmp(d$x, d$y, "glm", nfold = 1), "`nfold` must be at least 2")
  expect_error(lrncmp(d$x, d$y, "glm", cut = 1), "`cut` must be strictly")
  expect_error(lrncmp(d$x, d$y, "glm", cw = c(1, -1)), "`cw` must be positive")
  expect_error(lrncmp(d$x, rep(1, 60), "glm"), "`y` must hold both outcomes")
  expect_error(lrncmp(d$x, d$y, "glm", test = rep(c(TRUE, FALSE), c(58, 2))),
               "too few")
})

test_that("the built-in lasso and forest take the class weights", {
  set.seed(9)
  x <- matrix(rnorm(150 * 2), 150)
  y <- rbinom(150, 1, plogis(-1 + x[, 1] - x[, 2]))
  te <- rep(c(FALSE, TRUE), c(100, 50))
  r <- lrncmp(x, y, c("lasso", "forest"), test = te, nfold = 3,
              cw = c(1, 3))
  w <- ifelse(y == 1, 3, 1)[!te]
  # the refitted lasso: enpath() with the class weights, its own folds
  f <- enpath(x[!te, ], y[!te], fam = "binomial", alpha = 1,
              fold = rep_len(1:5, 100), w = w)
  k <- which(f$lambda == f$lmin)[1L]
  p <- stats::plogis(f$a0[k] + drop(x[te, ] %*% f$beta[, k]))
  tb <- r$tab[r$tab$set == "test" & r$tab$cw == 3, ]
  expect_equal(tb$tpr[tb$lrn == "lasso"], mean(p[y[te] == 1] > 0.5),
               tolerance = 1e-12)
  expect_equal(tb$fpr[tb$lrn == "lasso"], mean(p[y[te] == 0] > 0.5),
               tolerance = 1e-12)
  # the refitted forest: rfor() with the class weights
  q <- pmin(1, pmax(0, rfor(x[!te, ], y[!te], newx = x[te, ], seed = 1,
                            w = w)$pred))
  expect_equal(tb$tpr[tb$lrn == "forest"], mean(q[y[te] == 1] > 0.5),
               tolerance = 1e-12)
  # a heavier positive class flags more cases
  t1 <- r$tab[r$tab$set == "test" & r$tab$cw == 1, ]
  expect_gt(sum(tb$tpr + tb$fpr), sum(t1$tpr + t1$fpr))
})

test_that("the three built-in learners run", {
  set.seed(12)
  x <- matrix(rnorm(120 * 3), 120)
  y <- rbinom(120, 1, plogis(x[, 1]))
  r <- lrncmp(x, y, nfold = 2, seed = 5)
  expect_equal(r$tab$lrn, rep(c("glm", "lasso", "forest"), each = 3),
      tolerance = testthat_tolerance())
  expect_true(all(r$tab$auc >= 0 & r$tab$auc <= 1))
  expect_true(is.na(r$tab$size[r$tab$lrn == "forest"][1]))
  expect_lte(r$tab$size[r$tab$lrn == "lasso"][1], 3)
})
