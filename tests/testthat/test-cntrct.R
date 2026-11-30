kn1 <- function() {
  # reference group a: 10 heard, 8 released; group b: 10 heard, 6 released
  # with 2 failures (release 0.6, crime 0.2 per case heard)
  list(
    y = c(1, 1, 0, 1, 0, 0, 0, 0, NA, NA, 1, 1, 0, 0, 0, 0, NA, NA, NA, NA),
    rel = c(rep(TRUE, 8), FALSE, FALSE, rep(TRUE, 6), rep(FALSE, 4)),
    pri = c(0.9, 0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.95, 0.7,
            0.9, 0.2, 0.3, 0.4, 0.5, 0.6, 0.1, 0.2, 0.3, 0.4),
    len = rep(c("a", "b"), each = 10)
  )
}

test_that("cntrct reproduces the hand example of Kleinberg et al.", {
  k <- kn1()
  r <- cntrct(k$y, k$rel, k$pri, len = k$len)
  expect_identical(r$ref, "a")
  expect_equal(c(r$rl, r$cl), c(0.8, 0.3), tolerance = 1e-15)
  m <- r$cmp
  expect_identical(m$grp, "b")
  expect_equal(c(m$rel, m$crime, m$djail, m$dcrime), c(0.6, 0.2, 0.2, 0.1),
               tolerance = 1e-14)
  # same jail: jail 0.9 and 0.8, both failures: 0.10, a drop of 0.20
  expect_equal(c(m$cjail, m$rcrime, m$cratio), c(0.1, 0.2, 2),
               tolerance = 1e-14)
  # same crime: one more detained (+0.10) against the judges' +0.20
  expect_equal(c(m$xcrime, m$jratio), c(0.1, 0.5), tolerance = 1e-14)
  expect_equal(m$random, 0.225, tolerance = 1e-15)
  # the curve: one point per released case of a, crime from 0.3 to 0
  expect_equal(r$curve$jail, (0:8) / 10, tolerance = 1e-15)
  expect_equal(r$curve$crime, c(3, 2, 1, 1, 0, 0, 0, 0, 0) / 10,
               tolerance = 1e-15)
  expect_equal(r$curve$random, 0.3 * (1 - (0:8) / 8), tolerance = 1e-15)
  # tail: the contraction reaches 0.2 at priority 0.8; a's cases at or
  # above it are 0.9, 0.8 and 0.95 (detained): 3 of 10. b detains none of
  # its cases there, a one (0.95): b's extra detention there is -0.1
  expect_equal(m$tail, 0.3, tolerance = 1e-15)
  expect_equal(m$intail, (0 - 0.1) / 0.2, tolerance = 1e-14)
})

test_that("cntrct agrees with a literal computation, weights and ties", {
  set.seed(21)
  n <- 400
  len <- sample(c("g1", "g2", "g3"), n, TRUE)
  pri <- round(runif(n), 1)
  lr <- c(g1 = 0.9, g2 = 0.75, g3 = 0.6)[len]
  rel <- runif(n) < lr
  y <- ifelse(rel, rbinom(n, 1, pri), NA)
  w <- sample(1:3, n, TRUE)
  r <- cntrct(y, rel, pri, len = len, w = w)
  L <- len == "g1"
  nL <- sum(w[L])
  rl <- sum(w[L & rel]) / nL
  cl <- sum((w * ifelse(rel, y, 0))[L]) / nL
  expect_equal(c(r$rl, r$cl), c(rl, cl), tolerance = 1e-14)
  # C(x) at a jail x by literal detention of blocks, the last in part
  cx <- function(x) {
    k <- x * nL
    yy <- ifelse(rel, y, 0)
    out <- sum((w * yy)[L])
    for (p in sort(unique(pri[L & rel]), decreasing = TRUE)) {
      b <- L & rel & pri == p
      wb <- sum(w[b])
      f <- min(1, k / wb)
      out <- out - f * sum((w * yy)[b])
      k <- k - f * wb
      if (k <= 0) break
    }
    out / nL
  }
  for (h in c("g2", "g3")) {
    G <- len == h
    rh <- sum(w[G & rel]) / sum(w[G])
    ch <- sum((w * ifelse(rel, y, 0))[G]) / sum(w[G])
    m <- r$cmp[r$cmp$grp == h, ]
    expect_equal(m$cjail, cx(rl - rh), tolerance = 1e-12)
    # the smallest x with C(x) <= C_h, by bisection (C does not increase)
    lo <- 0
    hi <- rl
    for (it in 1:60) {
      mid <- (lo + hi) / 2
      if (cx(mid) <= ch + 1e-13) hi <- mid else lo <- mid
    }
    expect_equal(m$xcrime, hi, tolerance = 1e-10)
    expect_equal(m$cratio, (cl - cx(rl - rh)) / (cl - ch), tolerance = 1e-12)
  }
  # row order does not matter
  o <- sample(n)
  expect_equal(cntrct(y[o], rel[o], pri[o], len = len[o], w = w[o])$cmp,
               r$cmp, tolerance = testthat_tolerance())
  # weights 2 = the cases twice
  i <- rep(seq_len(n), w)
  expect_equal(cntrct(y[i], rel[i], pri[i], len = len[i])$cmp, r$cmp,
               tolerance = 1e-12)
})

test_that("cntrct forms groups from decision-makers within cells", {
  # cell A: five judges with release rates 1, .8, .6, .4, .2 (5 cases each);
  # cell B: four judges (fewer than minj = 5): no groups
  jr <- c(5, 4, 3, 2, 1)
  rel <- c(unlist(lapply(jr, function(k) rep(c(TRUE, FALSE), c(k, 5 - k)))),
           rep(c(TRUE, FALSE), 10))
  dm <- c(rep(paste0("A", 5:1), each = 5), rep(paste0("B", 1:4), each = 5))
  cell <- substr(dm, 1, 1)
  y <- ifelse(rel, rep(c(0, 1), 25), NA)
  pri <- seq_along(rel) / 100
  r <- cntrct(y, rel, pri, dm = dm, strata = cell)
  expect_equal(r$ncell, 1L, tolerance = testthat_tolerance())
  expect_equal(r$nout, 20L, tolerance = testthat_tolerance())
  expect_identical(r$ref, "1")
  expect_equal(r$cmp$rel, c(0.8, 0.6, 0.4, 0.2), tolerance = 1e-15)
  # ten judges in a cell, q = 5: positions 1..10 -> groups ceiling(p / 2)
  g <- .j2len(rep(1:10, each = 2), rep(c(1, 0), 10),
                         rep(1L, 20), rep(1, 20), 5, 5)
  expect_false(anyNA(g$g))
  # equal rates: ties by label, so groups 1..5 two judges each
  expect_equal(as.numeric(table(g$g)), rep(4, 5),
      tolerance = testthat_tolerance())
})

test_that("cntrct with a followed group (Table VI)", {
  k <- kn1()
  # group 2 ("y") on the cases 1, 3 and 9, 17, 18
  gr <- rep("x", 20)
  gr[c(1, 3, 9, 17, 18)] <- "y"
  r <- cntrct(k$y, k$rel, k$pri, len = k$len, grp = gr)
  m <- r$cmp
  # judges: b detains y at 2/10, a at 1/10 (case 9): extra 0.1
  expect_equal(m$fjail, 0.1, tolerance = 1e-15)
  expect_equal(m$fshare, 0.5, tolerance = 1e-15)
  # the rule detains 0.9 (y), then 0.8 (x): B(0.2) = 0.1, B(0.1) = 0.1
  expect_equal(c(m$frule, m$fcrime), c(0.1, 0.1), tolerance = 1e-15)
  # it reaches the judges' 0.1 of y at x = 0.1, before their 0.2 total
  expect_equal(c(m$xcap, m$ccap), c(0.1, 0.2), tolerance = 1e-15)
  expect_equal(r$curve$fjail[1:3], c(0, 0.1, 0.1), tolerance = 1e-15)
})

test_that("cntrct marg, intervals and refusals", {
  k <- kn1()
  r <- cntrct(k$y, k$rel, k$pri, len = k$len, bins = 2)
  mg <- r$marg
  expect_equal(nrow(mg), 4L, tolerance = testthat_tolerance())
  # bins of the 20 pooled priorities: 8 at or below 0.3, 12 above
  expect_equal(sum(mg$n), 20, tolerance = testthat_tolerance())
  expect_equal(sum(mg$n[mg$bin == 1]), 8, tolerance = testthat_tolerance())
  a1 <- mg[mg$grp == "a" & mg$bin == 1, ]
  expect_equal(a1$rate, 5 / 5, tolerance = testthat_tolerance())
  expect_equal(mg$diff[mg$grp == "a"], c(0, 0),
      tolerance = testthat_tolerance())
  set.seed(3)
  n <- 600
  dm <- sample(paste0("j", 1:10), n, TRUE)
  rel <- runif(n) < 0.5 + 0.04 * as.numeric(substring(dm, 2))
  pri <- runif(n)
  y <- ifelse(rel, rbinom(n, 1, pri), NA)
  b <- cntrct(y, rel, pri, dm = dm, nboot = 30, seed = 9)
  expect_equal(nrow(b$ci), 4L * 4L, tolerance = testthat_tolerance())
  expect_true(all(b$ci$lo <= b$ci$hi, na.rm = TRUE))
  expect_identical(cntrct(y, rel, pri, dm = dm, nboot = 30, seed = 9)$ci,
                   b$ci)
  expect_error(cntrct(k$y, k$rel, k$pri),
               "cntrct: `len`, or `dm` to form the leniency groups, must")
  expect_error(cntrct(k$y, k$rel, k$pri, len = k$len, nboot = 5),
               "cntrct: `dm` must be given for intervals")
  yb <- k$y
  yb[1] <- NA
  expect_error(cntrct(yb, k$rel, k$pri, len = k$len),
               "cntrct: `y` has missing values")
  expect_equal(cntrct(yb, k$rel, k$pri, len = k$len, narm = TRUE)$ndrop, 1L,
      tolerance = testthat_tolerance())
  expect_error(cntrct(k$y, k$rel, k$pri, len = k$len, ref = "z"),
               "cntrct: `ref` must be one of the leniency groups")
  expect_error(cntrct(k$y, k$rel, k$pri, len = k$len, grp = rep("u", 20)),
               "cntrct: `grp` must hold exactly two groups")
  expect_error(cntrct(k$y, k$rel, k$pri[-1], len = k$len),
               "cntrct: `pri` must be numbers, one per case")
  # the stricter group as reference: the other is not stricter
  s <- cntrct(k$y, k$rel, k$pri, len = k$len, ref = "b")$cmp
  expect_true(is.na(s$cjail))
  expect_true(is.na(s$jratio))
  expect_output(print(r), "cntrct: reference group a")
})
