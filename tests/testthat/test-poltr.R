# poltr(): the eight-row example by hand, depth 1 against every
# threshold and depth 2 against the enumeration of every tree, several
# actions, costs, the leaf size, quantile cuts, predict(), and the
# refusals.

# every depth-1 tree on rows i by brute force: the largest score sum
pbf1 <- function(i, g, x, mn = 1) {
  best <- max(colSums(g[i, , drop = FALSE]))
  for (j in seq_len(ncol(x))) {
    for (c in unique(x[i, j])) {
      l <- i[x[i, j] <= c]
      r <- i[x[i, j] > c]
      if (length(l) >= mn && length(r) >= mn) {
        best <- max(best, max(colSums(g[l, , drop = FALSE])) +
                      max(colSums(g[r, , drop = FALSE])))
      }
    }
  }
  best
}

pbf2 <- function(g, x, mn = 1) {
  i <- seq_len(nrow(x))
  best <- pbf1(i, g, x, mn)
  for (j in seq_len(ncol(x))) {
    for (c in unique(x[, j])) {
      l <- i[x[, j] <= c]
      r <- i[x[, j] > c]
      if (length(l) >= mn && length(r) >= mn) {
        best <- max(best, pbf1(l, g, x, mn) + pbf1(r, g, x, mn))
      }
    }
  }
  best
}

test_that("poltr: eight rows by hand", {
  # gains of treating x > c for c = 0..7: 5, 6, 8, 9, 6, 4, 5, 1
  dg <- c(-1, -2, -1, 3, 2, -1, 4, 1)
  x <- cbind(x = 1:8)
  f <- poltr(x, score = cbind(0, dg), depth = 1)
  expect_s3_class(f, "poltr")
  expect_identical(f$tree$var[1], "x")
  expect_identical(f$tree$cut[1], 3)
  expect_identical(f$tree$action, c(NA, 1L, 2L))
  expect_identical(f$tree$n, c(8L, 3L, 5L))
  expect_identical(f$total, 9)
  expect_identical(f$value, 9 / 8)
  expect_identical(f$base, 5)
  expect_identical(f$pred, rep(1:2, c(3, 5)))
  expect_true(f$exact)
  expect_identical(vapply(0:7, function(c) sum(dg[1:8 > c]), 0),
                   c(5, 6, 8, 9, 6, 4, 5, 1))
  # depth 2: treat 4-5 and 7-8, gain 10; the sum of the chosen scores
  f2 <- poltr(x, score = cbind(0, dg), depth = 2)
  expect_identical(f2$total, 10)
  expect_identical(f2$total, sum(cbind(0, dg)[cbind(1:8, f2$pred)]))
  # a cost of 2.5 per treated row: only 4 and 7 pay; best depth-1 tree
  # treats x > 3 at 9 - 5 * 2.5 < 0, so nobody
  fc <- poltr(x, score = cbind(0, dg), cost = 2.5, depth = 1)
  expect_identical(nrow(fc$tree), 1L)
  expect_identical(fc$tree$action, 1L)
  expect_identical(fc$total, 0)
  # leaves of at least four rows: x > 4 (6) beats x > 3 (not allowed)
  fm <- poltr(x, score = cbind(0, dg), depth = 1, minnode = 4)
  expect_identical(fm$tree$cut[1], 4)
  expect_identical(fm$total, 6)
  # row order and increasing transforms change nothing
  o <- c(3, 8, 1, 6, 2, 7, 5, 4)
  fo <- poltr(x[o, , drop = FALSE], score = cbind(0, dg)[o, ], depth = 1)
  expect_identical(fo$tree$cut[1], 3)
  expect_identical(fo$pred, f$pred[o])
  ft <- poltr(exp(x), score = cbind(0, dg), depth = 1)
  expect_identical(ft$pred, f$pred)
  expect_identical(ft$tree$cut[1], exp(3))
  expect_output(print(f), "poltr: policy tree of depth 1, 8 rows")
})

test_that("poltr: exhaustive search equals brute force", {
  for (s in 1:4) {
    set.seed(s)
    n <- 26
    x <- cbind(a = sample(1:6, n, TRUE), b = round(runif(n), 2),
               c = rnorm(n))
    g <- matrix(rnorm(n * (1 + s %% 3 + 1)), n)
    f1 <- poltr(x, score = g, depth = 1)
    expect_equal(f1$total, pbf1(seq_len(n), g, x), tolerance = 1e-12)
    f2 <- poltr(x, score = g, depth = 2)
    expect_equal(f2$total, pbf2(g, x), tolerance = 1e-12)
    expect_equal(f2$total, sum(g[cbind(seq_len(n), f2$pred)]),
                 tolerance = 1e-12)
    expect_identical(predict(f2, x), f2$pred)
    f3 <- poltr(x, score = g, depth = 2, minnode = 3)
    expect_equal(f3$total, pbf2(g, x, 3), tolerance = 1e-12)
    expect_true(all(f3$tree$n[is.na(f3$tree$col)] >= 3))
    expect_gte(f2$total, f1$total)
    expect_gte(f1$total, f1$base)
  }
})

test_that("poltr: scores from nuisances, quantile cuts, held-out value", {
  set.seed(6)
  n <- 1000
  x <- matrix(runif(n * 4), n)
  d <- rbinom(n, 1, 0.5)
  y <- 0.5 * (x[, 1] - 0.5) + (x[, 2] - 0.5) * d + 0.1 * rnorm(n)
  m0 <- 0.5 * (x[, 1] - 0.5)
  m1 <- m0 + x[, 2] - 0.5
  tr <- seq_len(n) <= 600
  f <- poltr(x[tr, ], y[tr], d[tr], m1[tr], m0[tr], 0.5, depth = 1)
  # truth: treat when x2 > 0.5
  expect_identical(f$tree$var[1], "x2")
  expect_lt(abs(f$tree$cut[1] - 0.5), 0.05)
  expect_false(f$exact)
  fe <- poltr(x[tr, ], y[tr], d[tr], m1[tr], m0[tr], 0.5, depth = 1,
              bins = Inf)
  expect_true(fe$exact)
  g <- cbind(m0 + (1 - d) * (y - m0) / 0.5, m1 + d * (y - m1) / 0.5)
  expect_equal(fe$total, pbf1(which(tr), g, x), tolerance = 1e-10)
  expect_lte(f$total, fe$total + 1e-10)
  p <- predict(f, x[!tr, ])
  expect_identical(p, ifelse(x[!tr, 2] <= f$tree$cut[1], 1L, 2L))
  v <- polval(y[!tr], d[!tr], p == 2, 0, m1 = m1[!tr], m0 = m0[!tr],
              ps = 0.5)$est
  # the rule's true gain over no treatment: E[(x2 - .5)+] = 0.125
  expect_lt(abs(v$est[3] - 0.125), 4 * v$se[3])
  # a data frame and a constant column
  df <- data.frame(k = 1, b = x[tr, 2])
  fd <- poltr(df, score = g[tr, ], depth = 2)
  expect_true(all(fd$tree$var %in% c("b", NA)))
})

test_that("poltr: refusals and one-leaf trees", {
  g <- cbind(0, c(1, 2, 3, 4))
  x <- cbind(a = c(1, 2, 3, 4))
  f <- poltr(x, score = g)
  expect_identical(nrow(f$tree), 1L)
  expect_identical(f$pred, rep(2L, 4))
  expect_identical(nrow(poltr(cbind(a = rep(1, 4)), score = -g)$tree), 1L)
  expect_error(poltr(x, score = g, depth = 3),
               "poltr: `depth` must be between 1 and 2")
  expect_error(poltr(x[1:3, , drop = FALSE], score = g),
               "poltr: `x` must have one row per observation, 4")
  expect_error(poltr(cbind(a = c(1, NA, 3, 4)), score = g),
               "poltr: `x` must be finite, with no missing values")
  expect_error(poltr(x, score = g, minnode = 0),
               "poltr: `minnode` must be at least 1")
  expect_error(poltr(x, score = g, bins = 1),
               "poltr: `bins` must be at least 2")
  expect_error(poltr(x, score = g[, 1]), "poltr: `score` must be a numeric")
  expect_error(poltr(x), "poltr: `y` must be numeric, got NULL")
  expect_error(predict(f, cbind(x, x)),
               "poltr: `newx` must have the 1 columns of the fit")
})

test_that("poltr: learned on one half, valued honestly on the other", {
  # no row has an effect: the tree's in-sample gain over treating no one
  # is positive by construction, the held-out value of its rule is not
  set.seed(12)
  n <- 2000
  x <- matrix(runif(n * 3), n)
  g <- cbind(rnorm(n), rnorm(n))
  h <- rep(c(TRUE, FALSE), n / 2)
  f <- poltr(x[h, ], score = g[h, ], depth = 2, minnode = 20)
  expect_gt(f$total - sum(g[h, 1]), 0)
  pv <- polval(pol = predict(f, x[!h, ]) - 1, pol2 = 0, score = g[!h, ])
  expect_lt(abs(pv$est$z[3]), 3)
  expect_equal(pv$est$est[3],
               mean((predict(f, x[!h, ]) == 2) * (g[!h, 2] - g[!h, 1])),
               tolerance = 1e-13)
})
