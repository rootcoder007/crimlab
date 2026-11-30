# polval() and poltr(): the AIPW value and the exhaustive depth-1 tree.

test_that("polval() score estimate and se are those of its help", {
  set.seed(4)
  n <- 50
  x <- runif(n)
  d <- rbinom(n, 1, 0.5)
  y <- x * d + rnorm(n)
  m1 <- x
  m0 <- rep(0, n)
  ps <- rep(0.4, n)
  pol <- as.numeric(x > 0.3)
  r <- polval(y, d, pol, m1 = m1, m0 = m0, ps = ps, cost = 0.1)
  expect_output(print(r))
  g1 <- m1 + d * (y - m1) / ps
  g0 <- m0 + (1 - d) * (y - m0) / (1 - ps)
  v <- pol * (g1 - 0.1) + (1 - pol) * g0
  e <- r$est[r$est$term == "value", ]
  expect_equal(e$est, mean(v), tolerance = 1e-12)
  expect_equal(e$se, sd(v) / sqrt(n), tolerance = 1e-12)
  expect_equal(e$lo, mean(v) - qnorm(0.975) * sd(v) / sqrt(n),
               tolerance = 1e-12)
})

test_that("poltr() depth 1 is the best single cut by brute force", {
  set.seed(5)
  n <- 40
  x <- cbind(a = runif(n), b = runif(n))
  sc <- cbind(rnorm(n), rnorm(n) + 2 * (x[, 2] > 0.6) - 1)
  f <- poltr(x, score = sc, depth = 1, minnode = 1)
  best <- max(colSums(sc))
  for (j in 1:2) {
    for (c0 in sort(unique(x[, j]))[-n]) {
      l <- x[, j] <= c0
      v <- max(colSums(sc[l, , drop = FALSE])) +
        max(colSums(sc[!l, , drop = FALSE]))
      best <- max(best, v)
    }
  }
  expect_equal(f$total, best, tolerance = 1e-10)
  expect_equal(f$value, best / n, tolerance = 1e-10)
})
