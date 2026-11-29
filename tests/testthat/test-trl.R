# rndtst(), ltnsq(), fct2k(), blndix() and rctanc() (R/trl.R). Expected
# values are written out from the published formulas, enumerated by brute
# force here, or taken from base R's stats (aov(), TukeyHSD(), lm(),
# ptukey()) and from the reference implementation named at each test.

# every assignment of n1 treated among n, by brute force
brute <- function(y, n1, f) {
  cb <- utils::combn(length(y), n1)
  apply(cb, 2L, f)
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
  expect_gte(s$seed, 0)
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
    expect_identical(dim(s$sq), as.integer(c(k, k)))
    expect_true(all(apply(s$sq, 1L, function(r) {
      all(sort(r) == LETTERS[seq_len(k)])
    })))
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
  expect_gte(ltnsq(3)$seed, 0)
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
  expect_identical(a$tab$df, ref[["Df"]])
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

test_that("fct2k() builds the full design in standard order", {
  d <- fct2k(3)$design
  expect_named(d, c("A", "B", "C"))
  expect_identical(d$A, rep(c(-1, 1), 4))
  expect_identical(d$B, rep(c(-1, -1, 1, 1), 2))
  expect_identical(d$C, rep(c(-1, 1), each = 4))
  f <- fct2k(3)
  expect_identical(f$defrel, "")
  expect_identical(f$res, NA_integer_)
  expect_identical(f$alias$effect, c("A", "B", "AB", "C", "AC", "BC", "ABC"))
  expect_identical(nrow(fct2k(15)$design), 32768L)
})

test_that("fct2k() gives the defining relation, aliases and resolution", {
  f <- fct2k(5, gen = "E = ABCD")
  expect_identical(f$defrel, "I = ABCDE")
  expect_identical(f$res, 5L)
  expect_identical(f$design$E, with(f$design, A * B * C * D))
  expect_identical(f$alias$alias[1:3], c("BCDE", "ACDE", "CDE"))
  # 2^(7-3) with signs: I = ABCE = -BCDF = -ADEF = ACDG = BDEG = -ABFG
  # = -CEFG, resolution IV
  g <- fct2k(7, gen = c("ABC", "-BCD", "G=ACD"))
  expect_identical(g$gen, c("E = ABC", "F = -BCD", "G = ACD"))
  expect_identical(g$defrel, paste("I = ABCE = -BCDF = -ADEF = ACDG = BDEG",
                                   "= -ABFG = -CEFG"))
  expect_identical(g$res, 4L)
  expect_identical(g$design$F, with(g$design, -B * C * D))
  expect_identical(g$alias$alias[[3L]],
                   "CE = -ACDF = -BDEF = BCDG = ADEG = -FG = -ABCEFG")
  # signs and spaces are read
  expect_identical(fct2k(4, gen = " + A B C")$gen, "D = ABC")
})

test_that("fct2k() estimates effects as lm() does, with Lenth's PSE", {
  # filtration rates of the 2^4 pilot plant experiment (Montgomery 2013,
  # example 6.2): the effects A 21.625, C 9.875, D 14.625, AC -18.125 and
  # AD 16.625
  y <- c(45, 71, 48, 65, 68, 60, 80, 65, 43, 100, 45, 104, 75, 86, 70, 96)
  e <- fct2k(4, y = y)
  ref <- 2 * stats::coef(stats::lm(y ~ A * B * C * D, e$design))[-1L]
  ref <- ref[match(e$eff$effect, gsub(":", "", names(ref), fixed = TRUE))]
  expect_equal(e$eff$est, unname(ref), tolerance = 1e-12)
  expect_equal(e$eff$est[c(1L, 4L, 8L, 5L, 9L)],
               c(21.625, 9.875, 14.625, -18.125, 16.625))
  expect_equal(e$mean, mean(y), tolerance = 1e-12)
  # Lenth by hand: the median |effect| is 2.625, s0 = 3.9375; the ten
  # effects below 2.5 s0 = 9.84375 have median 1.75, PSE = 2.625
  expect_identical(e$method, "lenth")
  expect_equal(e$eff$se, rep(1.5 * 1.75, 15), tolerance = 1e-12)
  expect_identical(e$df, 5)
  expect_equal(e$me, stats::qt(0.975, 5) * 2.625, tolerance = 1e-12)
  expect_equal(e$sme, stats::qt((1 + 0.95^(1 / 15)) / 2, 5) * 2.625,
               tolerance = 1e-12)
  expect_true(all(is.na(e$eff$p)))
  # every effect 0: no pseudo standard error
  expect_true(is.na(fct2k(2, y = c(1, 1, 1, 1))$me))
})

test_that("fct2k() tests effects with replicates as lm() does", {
  y <- c(45, 71, 48, 65, 68, 60, 80, 65, 43, 100, 45, 104, 75, 86, 70, 96)
  yr <- c(y, y + c(1, -2, 0, 3, -1, 2, 0, -3, 1, 1, -1, 2, 0, -2, 1, 0))
  e <- fct2k(4, y = yr, level = 0.9)
  d <- rbind(e$design, e$design)
  s <- summary(stats::lm(yr ~ A * B * C * D, d))$coefficients[-1L, ]
  s <- s[match(e$eff$effect, gsub(":", "", rownames(s), fixed = TRUE)), ]
  expect_identical(e$method, "replicates")
  expect_identical(e$df, 16L)
  expect_equal(e$eff$est, 2 * unname(s[, 1L]), tolerance = 1e-12)
  expect_equal(e$eff$se, 2 * unname(s[, 2L]), tolerance = 1e-12)
  expect_equal(e$eff$t, unname(s[, 3L]), tolerance = 1e-12)
  expect_equal(e$eff$p, unname(s[, 4L]), tolerance = 1e-10)
  expect_equal(e$me, stats::qt(0.95, 16) * e$eff$se[[1L]], tolerance = 1e-12)
  expect_true(is.na(e$sme))
  # a fraction: the effects of its eight runs
  h <- fct2k(4, gen = "ABC", y = y[1:8])
  expect_equal(h$eff$est[[1L]],
               mean(y[1:8][h$design$A > 0]) - mean(y[1:8][h$design$A < 0]),
               tolerance = 1e-12)
})

test_that("fct2k() takes the effects without building the contrasts", {
  # the effects as sums of each contrast column times y, by hand
  set.seed(5)
  y <- round(stats::rnorm(2^10 * 2), 3)
  e <- fct2k(10, y = y)
  b <- as.matrix(e$design)
  ref <- vapply(e$eff$effect, function(w) {
    x <- Reduce(`*`, as.data.frame(b[, strsplit(w, "", fixed = TRUE)[[1L]],
                                     drop = FALSE]))
    2 * sum(rep(x, 2L) * y) / length(y)
  }, 0)
  expect_equal(e$eff$est, unname(ref), tolerance = 1e-12)
  # 2^15 runs, y the column A: effect 2 for A and 0 for the others; the
  # contrast matrix would hold 2^30 numbers
  a <- fct2k(15, y = rep(c(-1, 1), 2^14))
  expect_identical(a$eff$est, c(2, rep(0, 2^15 - 2)))
})

test_that("fct2k() refuses bad generators and responses", {
  expect_error(fct2k(1), "fct2k: `k` must be between 2 and 15.",
               fixed = TRUE)
  expect_error(fct2k(3, gen = c("AB", "A")),
               paste("fct2k: `gen` must hold one word per added factor, from",
                     "1 to k - 2 of them."), fixed = TRUE)
  expect_error(fct2k(3, gen = NA_character_), "`gen` must hold one word",
               fixed = TRUE)
  expect_error(fct2k(4, gen = "AE"),
               paste("fct2k: the word of `gen` for factor D must hold",
                     "distinct letters of ABC."), fixed = TRUE)
  expect_error(fct2k(4, gen = "AA"), "distinct letters", fixed = TRUE)
  expect_error(fct2k(4, gen = "-"), "distinct letters", fixed = TRUE)
  expect_error(fct2k(4, gen = "E = ABC"),
               "fct2k: the word of `gen` for factor D must read \"D = ...\".",
               fixed = TRUE)
  expect_error(fct2k(4, gen = "D="), "must read", fixed = TRUE)
  expect_error(fct2k(3, y = 1:7),
               paste("fct2k: `y` must hold one response per run (8), or one",
                     "per run of each replicate."), fixed = TRUE)
  expect_error(fct2k(2, y = c(1, 2, NA, 4)),
               "fct2k: `y` must be finite", fixed = TRUE)
  expect_error(fct2k(2, y = 1:4, level = 2),
               "fct2k: `level` must be one number strictly between 0 and 1.",
               fixed = TRUE)
})

# James et al. (1996) written out cell by cell, guesses g by arms j, as
# the 'BI' package (version 1.2.0) lays the sums out
james <- function(x) {
  n <- sum(x)
  p <- t(x) / n
  w <- matrix(c(0, 0.5, 0.5, 0), 2L)
  pdk <- sum(p[3L, ])
  po <- pe <- d <- 0
  for (g in 1:2) {
    for (j in 1:2) {
      po <- po + w[g, j] * p[g, j] / (1 - pdk)
      pe <- pe + w[g, j] * sum(p[g, ]) * (sum(p[, j]) - p[3L, j]) /
        (1 - pdk)^2
      d <- d + w[g, j] * sum(p[g, ]) * (sum(p[, j]) - p[3L, j])
    }
  }
  kd <- (po - pe) / pe
  num <- 0
  for (g in 1:2) {
    for (j in 1:2) {
      ex <- 0
      for (r in 1:2) {
        ex <- ex + w[r, j] * sum(p[r, ]) + w[g, r] * (sum(p[, r]) - p[3L, r])
      }
      num <- num + p[g, j] * (1 - pdk)^2 * ((1 - pdk) * w[g, j] -
                                              (1 + kd) * ex)^2
    }
  }
  v2 <- pdk * (1 - pdk) - (1 - pdk) * (1 + kd) *
    (pdk + (1 - pdk) * (1 + kd) / 4)
  c((1 + pdk + (1 - pdk) * kd) / 2, sqrt((num / (4 * d^2) + v2) / n))
}

test_that("blndix() gives James' and Bang's indices", {
  # the CRISP trial as tabulated in Bang et al. (2004, table 7)
  x <- matrix(c(82, 29, 170, 27, 25, 83), 2, byrow = TRUE)
  b <- blndix(x)
  expect_named(b, c("index", "arm", "est", "se", "lo", "hi", "n"))
  expect_identical(b$index, c("james", "bang", "bang"))
  expect_identical(b$n, c(416, 281, 135))
  expect_equal(c(b$est[[1L]], b$se[[1L]]), james(x), tolerance = 1e-12)
  # Bang: (82 - 29) / 281 and (25 - 27) / 135
  expect_equal(b$est[2:3], c(53 / 281, -2 / 135), tolerance = 1e-12)
  pc <- 82 / 281
  pw <- 29 / 281
  expect_equal(b$se[[2L]], sqrt((pc * (1 - pc) + pw * (1 - pw) +
                                   2 * pc * pw) / 281), tolerance = 1e-12)
  z <- stats::qnorm(0.975)
  expect_equal(b$lo, b$est - z * b$se, tolerance = 1e-12)
  expect_equal(blndix(x, level = 0.9)$hi,
               b$est + stats::qnorm(0.95) * b$se, tolerance = 1e-12)
  # printed with 15 digits: 0.761517106842737, 0.0213600055754616
  expect_equal(b$est[[1L]], 0.761517106842737, tolerance = 1e-14)
  expect_equal(b$se[[1L]], 0.0213600055754616, tolerance = 1e-13)
  y <- matrix(c(48, 4, 330, 22, 30, 319), 2, byrow = TRUE)
  expect_equal(unlist(blndix(as.table(y))[1L, c("est", "se")]),
               james(y), tolerance = 1e-12, ignore_attr = TRUE)
})

test_that("blndix() reads the edges of the scale", {
  # no one knows: James 1 with no error; Bang 0
  b <- blndix(matrix(c(0, 0, 5, 0, 0, 4), 2, byrow = TRUE))
  expect_identical(b$est, c(1, 0, 0))
  expect_identical(b$se, c(0, 0, 0))
  # everyone right: James 0, Bang 1
  r <- blndix(matrix(c(5, 0, 0, 0, 4, 0), 2, byrow = TRUE))
  expect_equal(r$est, c(0, 1, 1), tolerance = 1e-12)
  # everyone wrong: Bang -1
  expect_equal(blndix(matrix(c(0, 5, 0, 4, 0, 0), 2, byrow = TRUE))$est[2:3],
               c(-1, -1), tolerance = 1e-12)
  # an empty arm
  e <- blndix(matrix(c(3, 1, 0, 0, 0, 0), 2, byrow = TRUE))
  expect_true(is.na(e$est[[3L]]))
  expect_true(is.na(e$se[[3L]]))
})

test_that("blndix() refuses what is not a table of counts", {
  m <- paste("blndix: `x` must be a 2 x 3 table of counts: arms (treatment,",
             "control) by guesses (treatment, control, don't know).")
  expect_error(blndix(matrix(1, 2, 2)), m, fixed = TRUE)
  expect_error(blndix(matrix(1, 3, 2)), m, fixed = TRUE)
  expect_error(blndix(matrix(c(1, 2, 3, 4, 5, 6.5), 2)), m, fixed = TRUE)
  expect_error(blndix(matrix(c(1, 2, 3, 4, 5, -1), 2)), m, fixed = TRUE)
  expect_error(blndix(matrix(c(1, 2, 3, 4, 5, NA), 2)), m, fixed = TRUE)
  expect_error(blndix(matrix(0, 2, 3)), m, fixed = TRUE)
  expect_error(blndix(1:6), m, fixed = TRUE)
  expect_error(blndix(matrix(1, 2, 3), level = 1.5),
               "blndix: `level` must be one number strictly between 0 and 1.",
               fixed = TRUE)
})

rcdat <- function() {
  set.seed(1)
  x <- cbind(age = rnorm(120, 30, 8), prior = rpois(120, 2))
  tr <- rep(0:1, 60)
  list(x = x, tr = tr,
       y = 5 + 2 * tr + 0.1 * x[, 1] - 0.5 * x[, 2] + rnorm(120),
       yb = rbinom(120, 1, plogis(-1 + tr + 0.3 * x[, 2])))
}

test_that("rctanc() gives Lin's estimate with the HC2 standard error", {
  d <- rcdat()
  r <- rctanc(d$y, d$tr, d$x)
  expect_named(r, c("tab", "n1", "n0", "fam", "level"))
  expect_identical(r$tab$method, c("lin", "unadj"))
  xc <- scale(d$x, scale = FALSE)
  m <- stats::lm(d$y ~ d$tr * xc)
  expect_equal(r$tab$est[[1L]], unname(stats::coef(m)[[2L]]),
               tolerance = 1e-10)
  # HC2 by hand from lm()'s hat values and model matrix
  z <- stats::model.matrix(m)
  a <- z %*% solve(crossprod(z))
  v <- sum(a[, 2L]^2 * stats::residuals(m)^2 / (1 - stats::hatvalues(m)))
  expect_equal(r$tab$se[[1L]], sqrt(v), tolerance = 1e-10)
})

test_that("rctanc() without covariates is Neyman's difference in means", {
  d <- rcdat()
  r <- rctanc(d$y, d$tr == 1)
  a <- d$y[d$tr == 1]
  b <- d$y[d$tr == 0]
  ney <- sqrt(stats::var(a) / 60 + stats::var(b) / 60)
  expect_equal(r$tab$est, rep(mean(a) - mean(b), 2), tolerance = 1e-12)
  expect_equal(r$tab$se, rep(ney, 2), tolerance = 1e-12)
  z <- stats::qnorm(0.95)
  r9 <- rctanc(d$y, d$tr, level = 0.9)
  expect_equal(r9$tab$lo, r9$tab$est - z * ney, tolerance = 1e-12)
  expect_equal(r9$tab$p, 2 * stats::pnorm(-abs(r9$tab$est / ney)),
               tolerance = 1e-12)
  # covariates as a data frame or a vector
  expect_identical(rctanc(d$y, d$tr, as.data.frame(d$x))$tab,
                   rctanc(d$y, d$tr, d$x)$tab)
  expect_equal(rctanc(d$y, d$tr, d$x[, 1])$tab,
               rctanc(d$y, d$tr, d$x[, 1, drop = FALSE])$tab, tolerance = 1e-12)
})

test_that("rctanc() standardises a logistic model for a 0/1 outcome", {
  d <- rcdat()
  r <- rctanc(d$yb, d$tr, d$x, fam = "binomial")
  expect_identical(r$tab$method, c("lin", "unadj", "gcomp"))
  g <- stats::glm(d$yb ~ d$tr + d$x, family = stats::binomial(),
                  control = stats::glm.control(epsilon = 1e-14))
  cf <- stats::coef(g)
  m0 <- stats::plogis(cf[[1L]] + d$x %*% cf[3:4])
  m1 <- stats::plogis(cf[[1L]] + cf[[2L]] + d$x %*% cf[3:4])
  dd <- mean(m1) - mean(m0)
  phi <- d$tr / 0.5 * (d$yb - m1) + m1 -
    (1 - d$tr) / 0.5 * (d$yb - m0) - m0 - dd
  expect_equal(r$tab$est[[3L]], dd, tolerance = 1e-8)
  expect_equal(r$tab$se[[3L]], sqrt(sum(phi^2)) / 120, tolerance = 1e-8)
  expect_identical(r$fam, "binomial")
  # without covariates it is the difference in proportions
  u <- rctanc(d$yb, d$tr, fam = "binomial")$tab
  expect_equal(u$est[[3L]], u$est[[2L]], tolerance = 1e-8)
})

test_that("rctanc() refuses what it cannot adjust", {
  d <- rcdat()
  expect_error(rctanc(d$y, d$tr, cbind(d$x, d$x[, 1])),
               "rctanc: the covariates are collinear, over both arms or",
               fixed = TRUE)
  expect_error(rctanc(d$y, d$tr, d$x[1:10, ]),
               "rctanc: `x` must be NULL or finite numeric covariates",
               fixed = TRUE)
  expect_error(rctanc(d$y, d$tr, data.frame(a = letters[1:20])),
               "`x` must be NULL or finite numeric", fixed = TRUE)
  expect_error(rctanc(d$y, d$tr, list()), "`x` must be NULL", fixed = TRUE)
  expect_error(rctanc(1:6, c(1, 1, 0, 0, 0, 0), 1:6),
               paste("rctanc: each arm needs at least 3 participants (the",
                     "covariates plus two)."), fixed = TRUE)
  expect_error(rctanc(d$y, d$tr, fam = "binomial"),
               "rctanc: with `fam = \"binomial\"`, `y` must be 0 or 1, both",
               fixed = TRUE)
  expect_error(rctanc(rep(1, 120), d$tr, fam = "binomial"),
               "both present", fixed = TRUE)
  # outcomes separated by the arm
  expect_error(rctanc(d$tr, d$tr, fam = "binomial"),
               "rctanc: the logistic model cannot be fitted", fixed = TRUE)
  expect_error(rctanc(d$y, d$tr, fam = "poisson"),
               "rctanc: `fam` must be one of", fixed = TRUE)
  expect_error(rctanc(d$y, d$tr, level = 0),
               "rctanc: `level` must be one number strictly between 0 and 1.",
               fixed = TRUE)
})
