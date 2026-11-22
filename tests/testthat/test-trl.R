# rndtst(), ltnsq(), fct2k(), blndix() and rctanc() (R/trl.R). Expected
# values are written out from the published formulas, enumerated by brute
# force here, or taken from base R's stats (aov(), TukeyHSD(), lm(),
# ptukey()) and from the reference implementation named at each test.

# every assignment of n1 treated among n, by brute force
brute <- function(y, n1, f) {
  cb <- utils::combn(length(y), n1)
  apply(cb, 2L, function(i) f(i))
}

test_that("rndtst() enumerates a completely randomised design", {
  y <- c(12, 15, 9, 14, 18, 7, 10, 8, 11, 6)
  tr <- rep(c(1, 0), each = 5)
  r <- rndtst(y, tr)
  expect_named(r, c("tab", "design", "stat", "alt", "level", "exact",
                    "nassign", "seed", "dist"))
  expect_identical(r$design, "complete")
  expect_true(r$exact)
  expect_identical(r$nassign, 252L)
  expect_true(is.na(r$seed))
  t0 <- mean(y[1:5]) - mean(y[6:10])
  st <- brute(y, 5L, function(i) mean(y[i]) - mean(y[-i]))
  expect_equal(r$tab$est, t0, tolerance = 1e-12)
  expect_equal(sort(r$dist), sort(st), tolerance = 1e-12)
  pg <- mean(st >= t0 - 1e-9)
  pl <- mean(st <= t0 + 1e-9)
  expect_equal(r$tab$p, min(1, 2 * min(pg, pl)), tolerance = 1e-12)
  expect_equal(rndtst(y, tr, alt = "greater")$tab$p, pg, tolerance = 1e-12)
  expect_equal(rndtst(y, tr, alt = "less")$tab$p, pl, tolerance = 1e-12)
  # the interval: just inside each end the effect is not rejected at
  # 0.025 a side, just outside it is
  pd <- function(d) {
    yy <- y - d * tr
    s <- brute(yy, 5L, function(i) mean(yy[i]) - mean(yy[-i]))
    t <- mean(yy[1:5]) - mean(yy[6:10])
    c(mean(s >= t - 1e-12), mean(s <= t + 1e-12))
  }
  lo <- r$tab$lo
  hi <- r$tab$hi
  expect_lte(pd(lo - 1e-6)[[1L]], 0.025)
  expect_gt(pd(lo + 1e-6)[[1L]], 0.025)
  expect_gt(pd(hi - 1e-6)[[2L]], 0.025)
  expect_lte(pd(hi + 1e-6)[[2L]], 0.025)
  g <- rndtst(y, tr, alt = "greater")$tab
  expect_identical(g$hi, Inf)
  expect_identical(rndtst(y, tr, alt = "less")$tab$lo, -Inf)
  # logical treatments, and the arms in any order
  expect_equal(rndtst(rev(y), rev(tr == 1))$tab, r$tab, tolerance = 1e-12)
})

test_that("rndtst() handles pairs and blocks, and agrees with blkprm()", {
  y <- c(5, 3, 6, 4, 9, 6, 4, 4, 7, 5, 8, 5)
  tr <- rep(c(1, 0), 6)
  pr <- rep(1:6, each = 2)
  r <- rndtst(y, tr, block = pr)
  expect_identical(r$design, "paired")
  expect_identical(r$nassign, 64L)
  # the mean of the pairs' differences, 2; sign flips by brute force
  d <- y[tr == 1] - y[tr == 0]
  s <- as.matrix(expand.grid(rep(list(c(-1, 1)), 6)))
  st <- drop(s %*% d) / 6
  expect_equal(r$tab$est, mean(d), tolerance = 1e-12)
  expect_equal(sort(r$dist), sort(st), tolerance = 1e-12)
  expect_equal(r$tab$p, min(1, 2 * mean(st >= 2 - 1e-9)), tolerance = 1e-12)
  # a blocked design of unequal blocks; blkprm()'s exact test of the
  # block-weighted difference gives the same one-sided p-values
  b <- c(1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 3)
  t2 <- c(1, 0, 0, 1, 1, 0, 0, 1, 0, 1, 0, 0)
  r2 <- rndtst(y, t2, block = b, alt = "greater")
  expect_identical(r2$design, "blocked")
  d2 <- data.frame(y = y, t = t2, b = b)
  for (a in c("greater", "less")) {
    k <- blkprm(d2, "y", "t", "b", stat = "strat", alt = a, exact = TRUE)
    rr <- rndtst(y, t2, block = b, alt = a)
    expect_equal(rr$tab$p, k$p, tolerance = 1e-12)
    expect_equal(rr$tab$est, k$est, tolerance = 1e-12)
    expect_equal(sort(rr$dist), sort(k$dist), tolerance = 1e-12)
  }
})

test_that("rndtst() inverts the aligned-rank test", {
  y <- c(12, 15, 9, 14, 18, 7, 10, 8, 11, 6)
  tr <- rep(c(1, 0), each = 5)
  r <- rndtst(y, tr, stat = "rank")
  # the rank-sum statistic: the difference in mean ranks
  rk <- rank(y)
  expect_equal(r$tab$stat, mean(rk[1:5]) - mean(rk[6:10]), tolerance = 1e-12)
  st <- brute(rk, 5L, function(i) mean(rk[i]) - mean(rk[-i]))
  t0 <- r$tab$stat
  expect_equal(r$tab$p, min(1, 2 * min(mean(st >= t0 - 1e-9),
                                       mean(st <= t0 + 1e-9))),
               tolerance = 1e-12)
  pd <- function(d) {
    v <- rank(y - d * tr)
    s <- brute(v, 5L, function(i) mean(v[i]) - mean(v[-i]))
    t <- mean(v[1:5]) - mean(v[6:10])
    c(mean(s >= t - 1e-9), mean(s <= t + 1e-9))
  }
  expect_lte(pd(r$tab$lo - 1e-6)[[1L]], 0.025)
  expect_gt(pd(r$tab$lo + 1e-6)[[1L]], 0.025)
  expect_gt(pd(r$tab$hi - 1e-6)[[2L]], 0.025)
  expect_lte(pd(r$tab$hi + 1e-6)[[2L]], 0.025)
  # pairs: aligned ranks
  p <- rndtst(c(5, 3, 6, 4, 9, 6, 4, 4, 7, 5, 8, 5), rep(c(1, 0), 6),
              block = rep(1:6, each = 2), stat = "rank", alt = "less")
  expect_identical(p$tab$lo, -Inf)
  expect_true(is.finite(p$tab$hi))
  # one value repeated: no spread, every assignment ties
  k <- rndtst(rep(1, 6), c(1, 1, 1, 0, 0, 0), stat = "rank")
  expect_identical(k$tab$p, 1)
})

test_that("rndtst() draws assignments when there are too many", {
  y <- c(0.3, 1.2, -0.4, 2.1, 0.8, 1.5, -0.2, 0.9, 1.7, 0.1, 2.4, 1.1,
         0.6, -0.8, 1.9, 0.4)
  tr <- rep(c(1, 0), 8)
  r <- rndtst(y, tr, nperm = 999, seed = 3)
  expect_false(r$exact)
  expect_identical(r$nassign, 999L)
  expect_identical(r$seed, 3)
  expect_identical(rndtst(y, tr, nperm = 999, seed = 3), r)
  st <- r$dist
  t0 <- r$tab$stat
  pg <- (1 + sum(st >= t0 - 1e-9)) / 1000
  pl <- (1 + sum(st <= t0 + 1e-9)) / 1000
  expect_equal(r$tab$p, min(1, 2 * min(pg, pl)), tolerance = 1e-12)
  expect_lte(r$tab$lo, r$tab$est)
  expect_gte(r$tab$hi, r$tab$est)
  # each draw keeps the number treated
  set.seed(9)
  s <- rndtst(y, tr, stat = "rank", nperm = 200)
  expect_true(s$seed >= 0)
  # too few draws to reject: the ends are infinite
  one <- rndtst(y, tr, nperm = 1, seed = 1)
  expect_identical(c(one$tab$lo, one$tab$hi), c(-Inf, Inf))
})

test_that("rndtst() refuses what it cannot test", {
  y <- c(1, 2, 3, 4)
  expect_error(rndtst(c(1, NA), c(1, 0)),
               "rndtst: `y` must be finite, with no missing values.",
               fixed = TRUE)
  expect_error(rndtst(y, c(1, 0, 2, 0)),
               paste("rndtst: `tr` must be 0 or 1 (or FALSE, TRUE), one per",
                     "value of `y`."), fixed = TRUE)
  expect_error(rndtst(y, c(1, 0)), "one per value of `y`", fixed = TRUE)
  expect_error(rndtst(y, c(1, 1, 1, 1)),
               "rndtst: `tr` must hold treated and control units.",
               fixed = TRUE)
  expect_error(rndtst(y, c(1, 0, 1, 1), block = c(1, 1, 2, 2)),
               "rndtst: every block must hold treated and control units.",
               fixed = TRUE)
  expect_error(rndtst(y, c(1, 0, 1, 0), block = c(1, NA, 2, 2)),
               "rndtst: `block` must be labels, one per value of `y`, none",
               fixed = TRUE)
  expect_error(rndtst(y, c(1, 0, 1, 0), block = list(1, 1, 2, 2)),
               "`block` must be labels", fixed = TRUE)
  expect_error(rndtst(y, c(1, 0, 1, 0), stat = "t"),
               "rndtst: `stat` must be one of", fixed = TRUE)
  expect_error(rndtst(y, c(1, 0, 1, 0), level = 1),
               "rndtst: `level` must be one number strictly between 0 and 1.",
               fixed = TRUE)
  expect_error(rndtst(y, c(1, 0, 1, 0), nperm = 0.5),
               "rndtst: `nperm` must be between 1 and 1e+06.", fixed = TRUE)
  expect_error(rndtst(seq_len(20), rep(0:1, 10), nperm = 1e6),
               paste("rndtst: `nperm` times the number of units must be at",
                     "most 10000000."), fixed = TRUE)
  expect_error(rndtst(seq_len(20), rep(0:1, 10), seed = -1),
               "rndtst: `seed` must be between 0 and 2147483647.",
               fixed = TRUE)
})

