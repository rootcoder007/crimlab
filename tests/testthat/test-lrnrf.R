# rfcls(): hand-computed margins, the documented definitions computed
# from a kept forest, the single-tree case against cartr(), and the
# out-of-bag tables and importances of 'randomForest' 4.7-1.2 on the same
# data (hard-coded; both are Monte Carlo, so within sampling error).

# absolute agreement within tol
near <- function(a, b, tol) expect_lt(max(abs(a - b)), tol)

rdat <- function() {
  set.seed(5)
  n <- 2000
  x <- matrix(round(rnorm(n * 6), 2), n,
              dimnames = list(NULL, paste0("v", 1:6)))
  pr <- plogis(-2.2 + 1.5 * x[, 1] - x[, 2] + x[, 1] * x[, 3])
  y <- factor(ifelse(runif(n) < pr, "fail", "none"),
              levels = c("none", "fail"))
  list(x = x, y = y)
}

test_that("rfcls: margins by hand", {
  v <- rbind(c(0.6, 0.3, 0.1), c(0.6, 0.3, 0.1), c(0.2, 0.2, 0.6))
  # true class 1: 0.6 - 0.3; true class 2: 0.3 - 0.6; true class 3
  near(.rfmrg(v, c(1L, 2L, 3L)), c(0.3, -0.3, 0.4), 1e-12)
  expect_equal(.rfmrg(rbind(c(0.55, 0.45)), 1L), 0.10)
  # ties go to the lowest class; no votes, no forecast
  expect_identical(.rfmax(rbind(c(0.5, 0.5), c(0.2, 0.8), c(NaN, NaN)),
                          c("a", "b")),
                   factor(c("a", "b", NA), levels = c("a", "b")))
  d <- rdat()
  f <- rfcls(d$x[1:300, ], d$y[1:300], ntree = 40)
  k <- as.integer(d$y[1:300])
  expect_equal(f$margin, 2 * f$vote[cbind(1:300, k)] - 1,
      tolerance = testthat_tolerance())
  expect_equal(rowSums(f$vote), rep(1, 300), tolerance = testthat_tolerance())
  expect_identical(f$class == d$y[1:300],
                   f$margin > 0 | (f$margin == 0 & k == 1L))
})

test_that("rfcls: one tree on all rows is the tree of cartr", {
  d <- rdat()
  i <- 1:200
  a <- rfcls(d$x[i, ], d$y[i], nbag = table(d$y[i]), repl = FALSE,
             ntree = 1, mtry = 6, keep = TRUE)
  b <- cartr(d$x[i, ], d$y[i], minsplit = 2, minbkt = 1, cp = 0)
  expect_length(a$mdl$var, nrow(b$tree))
  expect_identical(predict(a, d$x), predict(b, d$x))
  expect_identical(sort(a$mdl$cut[a$mdl$var >= 0]),
                   sort(b$tree$cut[b$tree$var != "<leaf>"]))
  # every row in the bag: no out-of-bag vote
  expect_true(all(a$noob == 0L))
  expect_true(all(is.na(a$class)))
  # the same with a categorical column and three classes
  set.seed(3)
  # (distinct values of z, so that every leaf is of one class and cartr
  # keeps every split)
  x <- data.frame(g = sample(letters[1:5], 150, TRUE), z = sample(150) / 10)
  y <- sample(c("p", "q", "r"), 150, TRUE)
  a <- rfcls(x, y, nbag = table(y), repl = FALSE, ntree = 1, mtry = 2,
             keep = TRUE)
  b <- cartr(x, y, minsplit = 2, minbkt = 1, cp = 0)
  expect_identical(predict(a, x), predict(b, x))
  nw <- data.frame(g = c("a", "zz"), z = c(0, 0.3))
  expect_identical(predict(a, nw), predict(b, nw))
  # and then the order of the rows does not matter
  o <- sample(150)
  a2 <- rfcls(x[o, ], y[o], nbag = table(y), repl = FALSE, ntree = 1,
              mtry = 2, keep = TRUE)
  expect_identical(predict(a2, x), predict(a, x))
})

test_that("rfcls: out-of-bag votes, table and errors from definitions", {
  d <- rdat()
  i <- 1:400
  # one tree on half of each class: the rows left out get its vote
  nk <- table(d$y[i])
  f <- rfcls(d$x[i, ], d$y[i], nbag = nk %/% 2, repl = FALSE, ntree = 1,
             keep = TRUE)
  out <- f$noob == 1L
  expect_equal(sum(out), sum(nk - nk %/% 2), tolerance = testthat_tolerance())
  expect_equal(as.numeric(tapply(out, d$y[i], sum)),
               as.numeric(nk - nk %/% 2), tolerance = testthat_tolerance())
  expect_equal(f$vote[out, ], predict(f, d$x[i, ][out, ], "vote"),
      tolerance = testthat_tolerance())
  expect_true(all(is.na(f$vote[!out, ])))
  # a forest: the forecast, the table and its two readings
  f <- rfcls(d$x[i, ], d$y[i], ntree = 60, newx = d$x[401:420, ],
             keep = TRUE)
  expect_identical(f$class, factor(c("none", "fail")[max.col(f$vote, "first")],
                                   levels = c("none", "fail")))
  tb <- table(d$y[i], f$class)
  expect_equal(unclass(f$conf), unclass(tb), ignore_attr = TRUE)
  expect_equal(f$err$cerr, c(tb[1, 2] / sum(tb[1, ]), tb[2, 1] / sum(tb[2, ])),
      tolerance = testthat_tolerance())
  expect_equal(f$err$ferr, c(tb[2, 1] / sum(tb[, 1]), tb[1, 2] / sum(tb[, 2])),
      tolerance = testthat_tolerance())
  # new rows: shares over all trees, the same from the kept forest
  expect_equal(f$pvote, predict(f, d$x[401:420, ], "vote"),
      tolerance = testthat_tolerance())
  expect_identical(f$pred, predict(f, d$x[401:420, ]))
  expect_true(all(abs(f$pvote * 60 - round(f$pvote * 60)) < 1e-9))
  v <- predict(f, d$x[401:403, ], "vote")
  l <- log(pmax(v, .Machine$double.eps))
  expect_equal(predict(f, d$x[401:403, ], "clogit"), l - rowMeans(l),
      tolerance = testthat_tolerance())
  expect_error(predict(rfcls(d$x[i, ], d$y[i], ntree = 2), d$x),
               "fit it with `keep = TRUE`")
})

test_that("rfcls: the bags are drawn as documented", {
  d <- rdat()
  i <- 1:600
  y <- d$y[i]
  B <- 400
  # all rows, with replacement: out of a bag with chance (1 - 1/n)^n
  f <- rfcls(d$x[i, ], y, ntree = B, mtry = 1, minnode = 600)
  expect_equal(mean(f$noob) / B, (1 - 1 / 600)^600, tolerance = 0.01)
  # strata: (1 - 1/n_k)^m_k for a row of class k
  nk <- table(y)
  nb <- c(none = 100, fail = 200)
  f <- rfcls(d$x[i, ], y, nbag = nb, ntree = B, mtry = 1, minnode = 600)
  expect_equal(as.numeric(tapply(f$noob, y, mean)) / B,
               as.numeric((1 - 1 / nk)^nb), tolerance = 0.01)
  # without replacement every tree leaves n - sum(nbag) rows out
  f <- rfcls(d$x[i, ], y, nbag = nb %/% 2, repl = FALSE, ntree = 50,
             mtry = 1, minnode = 600)
  expect_identical(sum(f$noob), 50L * (600L - 150L))
  expect_equal(as.numeric(tapply(f$noob, y, mean)) / 50,
               as.numeric(1 - (nb %/% 2) / nk), tolerance = 0.03)
  # chances: weight 0 is never drawn; a row with share q of the weight is
  # out with chance (1 - q)^m
  w <- rep(c(0, 1, 3), 200)
  f <- rfcls(d$x[i, ], y, w = w, ntree = B, mtry = 1, minnode = 600)
  expect_true(all(f$noob[w == 0] == B))
  expect_equal(c(mean(f$noob[w == 1]), mean(f$noob[w == 3])) / B,
               (1 - c(1, 3) / 800)^400, tolerance = 0.01)
  f <- rfcls(d$x[i, ], y, w = w, nbag = c(none = 60, fail = 30),
             repl = FALSE, ntree = B, mtry = 1, minnode = 600)
  expect_true(all(f$noob[w == 0] == B))
  expect_identical(sum(f$noob), as.integer(B) * (600L - 90L))
  expect_lt(mean(f$noob[w == 3]), mean(f$noob[w == 1]))
})

test_that("rfcls: bags that favour a class move the table (Berk)", {
  d <- rdat()
  rate <- function(nb) {
    g <- rfcls(d$x, d$y, nbag = nb, ntree = 300, seed = 2)
    c(fn = g$conf["fail", "none"] / 438, fp = g$conf["none", "fail"] / 1562,
      ratio = g$conf["none", "fail"] / g$conf["fail", "none"])
  }
  a <- rate(c(none = 400, fail = 100))
  b <- rate(c(none = 250, fail = 250))
  c3 <- rate(c(none = 100, fail = 400))
  # more failures in a bag: fewer missed failures, more false alarms
  expect_gt(a["fn"], b["fn"])
  expect_gt(b["fn"], c3["fn"])
  expect_lt(a["fp"], b["fp"])
  expect_lt(b["fp"], c3["fp"])
  expect_lt(a["ratio"], 1)
  expect_gt(b["ratio"], 1)
  expect_gt(c3["ratio"], 10)
  # randomForest(strata = y, sampsize = nb), 300 trees: FN 266, 113, 34
  # and FP 58, 308, 804
  near(unname(c(a["fn"], b["fn"], c3["fn"])), c(266, 113, 34) / 438, 0.04)
  near(unname(c(a["fp"], b["fp"], c3["fp"])), c(58, 308, 804) / 1562, 0.03)
})

test_that("rfcls: importance by class", {
  d <- rdat()
  f <- rfcls(cbind(d$x, k = 1), d$y, ntree = 300, imp = TRUE, seed = 1)
  # randomForest(importance = TRUE), importance(scale = FALSE), 300 trees
  ref <- cbind(none = c(0.0415, 0.0230, 0.0140, -0.0005, 0, 0.0008),
               fail = c(0.1573, 0.0888, 0.0512, 0.0019, 0.0028, 0.0025),
               all = c(0.0667, 0.0373, 0.0221, 0, 0.0006, 0.0012))
  near(unname(f$imp[1:6, ]), unname(ref), 0.02)
  expect_identical(dimnames(f$imp),
                   list(c(paste0("v", 1:6), "k"), c("none", "fail", "all")))
  # a column no tree can split on
  expect_identical(unname(f$imp["k", ]), c(0, 0, 0))
  # the out-of-bag table of randomForest: 1470 92 / 230 208
  near(as.numeric(f$conf) / 2000, c(1470, 230, 92, 208) / 2000, 0.02)
  # one column that tells two equal classes apart: shuffled among the
  # rows left out it is right about half the time
  x <- cbind(s = rep(c(-1, 1), 200) + runif(400, -0.5, 0.5))
  g <- rfcls(x, rep(c("a", "b"), 200), ntree = 300, imp = TRUE)
  near(unname(g$imp[1, ]), c(0.5, 0.5, 0.5), 0.03)
  expect_null(rfcls(x, rep(c("a", "b"), 200), ntree = 5)$imp)
})

test_that("rfcls: randomForest's forest", {
  # randomForest() of randomForest (300 trees, 300 per class), stored in
  # ref/lrnrf.txt by dev/ref/lrnrf.R
  d <- rdat()
  r <- refget("lrnrf")
  expect_equal(sum(d$x), r$inp, tolerance = 1e-12, info = "inputs changed")
  set.seed(1)
  f <- rfcls(d$x, d$y, nbag = c(300, 300), ntree = 300, imp = TRUE)
  near(as.numeric(f$conf) / 2000, r$conf / 2000, 0.02)
  near(unname(f$imp), r$imp, 0.02)
})

test_that("rfcls: seeds, classes and refusals", {
  d <- rdat()
  x <- d$x[1:120, ]
  y <- d$y[1:120]
  a <- rfcls(x, y, ntree = 30, imp = TRUE, keep = TRUE, seed = 7)
  expect_identical(rfcls(x, y, ntree = 30, imp = TRUE, keep = TRUE, seed = 7),
                   a)
  expect_false(identical(rfcls(x, y, ntree = 30, seed = 8)$vote, a$vote))
  y3 <- rep(c(2, 10, 5), 40)
  f <- rfcls(x, y3, ntree = 20, nbag = c("10" = 20, "2" = 20, "5" = 20))
  expect_identical(f$lev, c("2", "5", "10"))
  expect_identical(dim(f$conf), c(3L, 3L))
  expect_output(print(f), "bags of 20, 20, 20 rows by class")
  pdf(NULL)
  on.exit(dev.off())
  expect_invisible(plot(f))
  expect_error(rfcls(x[1, , drop = FALSE], "a"), "at least two rows")
  expect_error(rfcls(x, rep("a", 120)), "`y` is constant")
  xn <- x
  xn[3, 2] <- NA
  expect_error(rfcls(xn, y), "column `v2` has some")
  expect_error(rfcls(x, y, mtry = 7), "`mtry` must be between 1 and 6")
  expect_error(rfcls(x, y, nbag = c(5, 5, 5)), "one value per class")
  expect_error(rfcls(x, y, nbag = c(none = 500, fail = 5), repl = FALSE),
               "asks for 500 rows of class none")
  expect_error(rfcls(x, y, nbag = c(0, 0)), "not all 0")
  expect_error(rfcls(x, y, w = rep(-1, 120)), "`w` must be at least 0")
  expect_error(rfcls(x, y, ntree = 0), "`ntree` must be at least 1")
  expect_error(rfcls(x, y, seed = -1), "`seed`")
  expect_error(rfcls(x, y, newx = x[, 1:2]), "the 6 columns of `x`")
  expect_error(rfcls(x, y, keep = NA), "`keep` must be TRUE or FALSE")
})
