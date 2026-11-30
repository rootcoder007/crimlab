# tmpaud() and lipaud() recomputed from the definitions in their help.

test_that("tmpaud() cell metrics are those of its help", {
  set.seed(18)
  n <- 900
  g <- sample(c("a", "b", "c"), n, TRUE)
  per <- sample(c("p1", "p2"), n, TRUE)
  pr <- c(a = 0.4, b = 0.25, c = 0.3)[g]
  p <- rbinom(n, 1, pr)
  r <- tmpaud(p, g, per)
  pool <- tapply(p, g, mean)
  b <- names(which.max(pool))
  gin <- function(x) {
    x <- sort(x)
    k <- length(x)
    2 * sum(seq_len(k) * x) / (k * sum(x)) - (k + 1) / k
  }
  for (q in c("p1", "p2")) {
    s <- per == q
    rt <- tapply(p[s], g[s], mean)
    o <- setdiff(names(rt), b)
    dpv <- rt[o] - rt[b]
    cl <- r$cells[r$cells$period == q, ]
    expect_equal(cl$di, unname(min(rt[o] / rt[b])), tolerance = 1e-12)
    expect_equal(cl$dp, unname(dpv[which.max(abs(dpv))]), tolerance = 1e-12)
    expect_equal(cl$gini, gin(rt), tolerance = 1e-12)
    expect_equal(cl$bas, cl$dp * cl$gini, tolerance = 1e-12)
  }
  expect_identical(r$base, b)
  f <- fairdf(p, g)
  rt <- tapply(p, g, mean)
  dpv <- rt[names(rt) != b] - rt[b]
  expect_equal(unname(f$sum["bas"]),
               unname(dpv[which.max(abs(dpv))]) * gin(rt), tolerance = 1e-12)
})

test_that("lipaud() gaps, ratios and violations are those of its help", {
  x <- c(1, 2, 2.5, 6, 6)
  h <- c(0.10, 0.20, 0.60, 0.65, 0.70)
  r <- lipaud(h, dist(x), lip = 0.2)
  pr <- t(combn(5, 2))
  d <- abs(x[pr[, 1]] - x[pr[, 2]])
  gp <- abs(h[pr[, 1]] - h[pr[, 2]])
  r0 <- ifelse(gp > 0, Inf, 0)
  rt <- ifelse(d > 0, gp / d, r0)
  expect_equal(cbind(r$pairs$i, r$pairs$j), pr,
      tolerance = testthat_tolerance())
  expect_equal(r$pairs$ratio, rt, tolerance = 1e-12)
  expect_identical(r$pairs$viol, gp > 0.2 * d)
  expect_identical(r$lreq, Inf)
  expect_identical(r$nviol, sum(gp > 0.2 * d))
  expect_equal(r$rate, mean(gp > 0.2 * d), tolerance = testthat_tolerance())
})
