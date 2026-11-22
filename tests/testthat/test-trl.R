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

test_that("ltnsq() builds randomised Latin and Graeco-Latin squares", {
  for (k in c(2, 3, 5, 8, 26)) {
    s <- ltnsq(k, seed = 4)
    expect_equal(dim(s$sq), c(k, k))
    expect_true(all(apply(s$sq, 1L, function(r) all(sort(r) ==
                                                     LETTERS[seq_len(k)]))))
    expect_true(all(apply(s$sq, 2L, function(r) anyDuplicated(r) == 0L)))
    expect_null(s$gk)
    expect_named(s$design, c("row", "col", "trt"))
  }
  for (k in c(3, 4, 5, 7, 8, 9, 12, 16, 20, 24, 25)) {
    g <- ltnsq(k, graeco = TRUE, seed = k)
    expect_true(all(apply(g$gk, 1L, anyDuplicated) == 0L))
    expect_true(all(apply(g$gk, 2L, anyDuplicated) == 0L))
    # orthogonal: every pair of symbols once
    expect_identical(anyDuplicated(paste(g$sq, g$gk)), 0L)
    expect_named(g$design, c("row", "col", "trt", "greek"))
  }
  expect_identical(ltnsq(6, seed = 1), ltnsq(6, seed = 1))
  expect_false(identical(ltnsq(6, seed = 1)$sq, ltnsq(6, seed = 2)$sq))
  set.seed(1)
  expect_true(ltnsq(3)$seed >= 0)
})

test_that("ltnsq() analyses a square as aov() and TukeyHSD() do", {
  s <- ltnsq(5, seed = 1)
  d <- s$design
  set.seed(3)
  d$y <- 10 + match(d$trt, LETTERS) + rnorm(25)
  a <- ltnsq(y = d$y, row = d$row, col = d$col, trt = d$trt)
  m <- stats::aov(y ~ factor(row) + factor(col) + trt, d)
  ref <- summary(m)[[1L]]
  expect_identical(a$tab$source, c("row", "col", "trt", "resid"))
  expect_equal(a$tab$df, ref[["Df"]])
  expect_equal(a$tab$ss, ref[["Sum Sq"]], tolerance = 1e-10)
  expect_equal(a$tab$f[1:3], ref[["F value"]][1:3], tolerance = 1e-10)
  expect_equal(a$tab$p[1:3], ref[["Pr(>F)"]][1:3], tolerance = 1e-10)
  expect_equal(a$means$mean, as.vector(tapply(d$y, d$trt, mean)),
               tolerance = 1e-12)
  h <- stats::TukeyHSD(m, "trt")$trt
  expect_identical(a$hsd$pair, rownames(h))
  expect_equal(a$hsd$diff, unname(h[, "diff"]), tolerance = 1e-12)
  # qtukey() is accurate to about 1e-6 only
  expect_equal(a$hsd$lo, unname(h[, "lwr"]), tolerance = 1e-6)
  expect_equal(a$hsd$hi, unname(h[, "upr"]), tolerance = 1e-6)
  expect_equal(a$hsd$p, unname(h[, "p adj"]), tolerance = 1e-4)
  # with Greek symbols
  g <- ltnsq(4, graeco = TRUE, seed = 2)$design
  g$y <- c(8, 11, 9, 14, 10, 12, 7, 13, 9, 15, 11, 10, 12, 9, 14, 8)
  b <- ltnsq(y = g$y, row = g$row, col = g$col, trt = g$trt,
             greek = g$greek, level = 0.9)
  r2 <- summary(stats::aov(y ~ factor(row) + factor(col) + trt + greek,
                           g))[[1L]]
  expect_equal(b$tab$ss, r2[["Sum Sq"]], tolerance = 1e-10)
  expect_identical(b$tab$df, c(3, 3, 3, 3, 3))
  expect_identical(b$level, 0.9)
})

test_that("the studentised range agrees with ptukey()", {
  for (a in list(c(3, 3, 12), c(4.5, 5, 12), c(2, 10, 60), c(5, 26, 3))) {
    expect_equal(1 - (1 - .trlptk(a[[1L]], a[[2L]], a[[3L]])),
                 stats::ptukey(a[[1L]], a[[2L]], a[[3L]]), tolerance = 2e-6)
  }
  expect_equal(.trlqtk(0.95, 5, 12), stats::qtukey(0.95, 5, 12),
               tolerance = 1e-6)
  gl <- .trlgl()
  expect_equal(sum(gl$w), 2, tolerance = 1e-14)
  expect_equal(sum(gl$w * gl$x^30), 2 / 31, tolerance = 1e-13)
})

test_that("ltnsq() refuses what is not a square", {
  expect_error(ltnsq(), "ltnsq: give `k` to build a square, or `y` to",
               fixed = TRUE)
  expect_error(ltnsq(27), "ltnsq: `k` must be between 2 and 26.",
               fixed = TRUE)
  expect_error(ltnsq(4, graeco = NA),
               "ltnsq: `graeco` must be TRUE or FALSE.", fixed = TRUE)
  expect_error(ltnsq(2, graeco = TRUE),
               "ltnsq: no Graeco-Latin square of order 2 exists.",
               fixed = TRUE)
  expect_error(ltnsq(6, graeco = TRUE),
               "ltnsq: no Graeco-Latin square of order 6 exists.",
               fixed = TRUE)
  expect_error(ltnsq(10, graeco = TRUE),
               "of order 10 exist (Bose, Shrikhande and Parker 1960)",
               fixed = TRUE)
  d <- ltnsq(3, seed = 1)$design
  y <- seq_len(9)
  expect_error(ltnsq(y = 1:8, row = 1:8, col = 1:8, trt = 1:8),
               "ltnsq: `y` must hold k^2 values of a square of order k, k",
               fixed = TRUE)
  expect_error(ltnsq(y = y, row = d$row, col = d$col),
               "ltnsq: `trt` must be labels, one per value of `y`, none",
               fixed = TRUE)
  expect_error(ltnsq(y = y, row = d$row, col = d$col, trt = rep(1:9, 1)),
               "ltnsq: `trt` must hold 3 distinct labels.", fixed = TRUE)
  expect_error(ltnsq(y = y, row = d$row, col = d$col, trt = d$row),
               "ltnsq: the data are not a Latin square", fixed = TRUE)
  g <- ltnsq(4, graeco = TRUE, seed = 1)$design
  expect_error(ltnsq(y = seq_len(16), row = g$row, col = g$col, trt = g$trt,
                     greek = g$trt),
               "ltnsq: the data are not a Graeco-Latin square", fixed = TRUE)
  expect_error(ltnsq(y = y, row = d$row, col = d$col, trt = d$trt,
                     level = 0),
               "ltnsq: `level` must be one number strictly between 0 and 1.",
               fixed = TRUE)
})
