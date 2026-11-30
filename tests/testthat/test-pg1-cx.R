# The formulas of the cstcrv, ctabx, ctrhon and cxsim pages, from their
# definitions.

test_that("cstcrv: cumulative gain and cost, trapezoid area", {
  set.seed(18)
  n <- 40
  pri <- sample(n)
  sc <- rnorm(n, 1)
  cs <- runif(n, 1, 3)
  r <- cstcrv(pri, score = sc, cost = cs, q = (1:4) / 4, nboot = 0)
  o <- order(-pri)
  g <- cumsum(sc[o]) / n
  k <- cumsum(cs[o]) / n
  expect_equal(r$curve$gain, g[(1:4) * 10], tolerance = 1e-14)
  expect_equal(r$curve$cost, k[(1:4) * 10], tolerance = 1e-14)
  x <- c(0, k / k[n])
  y <- c(0, g / g[n])
  a <- sum(diff(x) * (y[-1] + y[-(n + 1)]) / 2) - 0.5
  expect_equal(r$est$est, a, tolerance = 1e-12)
})

test_that("ctabx: X2, G2, V, the contingency coefficient", {
  a <- c("x", "x", "y", "y", "y", "z", "z", "x", "y", "z", "x", "y")
  b <- c("p", "q", "p", "p", "q", "q", "q", "p", "p", "q", "p", "q")
  r <- ctabx(a, b)
  t <- table(a, b)
  e <- outer(rowSums(t), colSums(t)) / sum(t)
  x2 <- sum((t - e)^2 / e)
  g2 <- 2 * sum(ifelse(t > 0, t * log(t / e), 0))
  s <- r$stat
  expect_equal(s$chisq, x2, tolerance = 1e-14)
  expect_equal(s$g2, g2, tolerance = 1e-14)
  expect_equal(s$v, sqrt(x2 / (12 * 1)), tolerance = 1e-14)
  expect_equal(s$cc, sqrt(x2 / (x2 + 12)), tolerance = 1e-14)
})

test_that("ctrhon: honest leaf means and their standard errors", {
  set.seed(19)
  n <- 200
  x <- matrix(runif(n * 2), n)
  sc <- ifelse(x[, 1] > 0.5, 2, 0) + rnorm(n)
  r <- ctrhon(x, score = sc, depth = 1, minnode = 10, seed = 2)
  est <- setdiff(seq_len(n), r$split)
  lf <- r$leaf
  for (l in unique(lf[est])) {
    i <- est[lf[est] == l]
    nd <- r$tree[r$tree$node == l, ]
    expect_equal(nd$est, mean(sc[i]), tolerance = 1e-12)
    expect_equal(nd$se, sd(sc[i]) / sqrt(length(i)), tolerance = 1e-12)
  }
})

test_that("cxsim: bias, sd, rmse and cover from its own draws", {
  r <- cxsim(reps = 6, n = 300, ncl = 6, seed = 5)
  b <- log(1.3)
  for (e in c("mixed", "matched")) {
    d <- r$draws[r$draws$est == e & is.finite(r$draws$b), ]
    s <- r$res[r$res$est == e, ]
    expect_equal(s$bias, mean(d$b) - b, tolerance = 1e-12)
    expect_equal(s$sd, sd(d$b), tolerance = 1e-12)
    expect_equal(s$rmse, sqrt(mean((d$b - b)^2)), tolerance = 1e-12)
    expect_equal(s$cover, mean(d$lo <= b & b <= d$hi), tolerance = 1e-12)
  }
})
