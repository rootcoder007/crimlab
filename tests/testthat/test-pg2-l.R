# The formulas of the help pages of R/kscan.R, R/ladrbd.R, R/lckbox.R and
# R/ldasrc.R, computed from their definitions in plain R and compared with
# the functions.

test_that("kscan() log-likelihood ratio of the top cluster", {
  set.seed(4)
  x <- c(runif(40), rep(0.5, 8) + runif(8, 0, 0.01))
  y <- c(runif(40), rep(0.5, 8) + runif(8, 0, 0.01))
  t <- c(runif(40, 0, 100), runif(8, 50, 52))
  k <- kscan(x, y, t, r = 0.05, tw = 5, nsim = 0)
  cl <- k$cl[1, ]
  n <- 48
  c1 <- cl$n
  e <- cl$ncirc * cl$nwin / n
  llr <- c1 * log(c1 / e) + (n - c1) * log((n - c1) / (n - e))
  expect_equal(cl$exp, e, tolerance = 1e-12)
  expect_equal(cl$llr, llr, tolerance = 1e-10)
})

test_that("ladrbd() follows the Ladder recursion", {
  l <- c(0.30, 0.295, 0.27, 0.268, 0.24)
  r <- ladrbd(l, eta = 0.01)
  rel <- numeric(5)
  b <- Inf
  for (i in 1:5) {
    if (l[i] < b - 0.01) b <- 0.01 * round(l[i] / 0.01)
    rel[i] <- b
  }
  expect_equal(r$tab$released, rel, tolerance = 1e-14)
})

test_that("lckbox() sizes by largest remainder", {
  b <- lckbox(n = 103, hold = c(clus = 0, case = 0),
              parts = c(train = 0.4, imp = 0.4, test = 0.2), seed = 1)
  tab <- table(b$part)
  expect_equal(as.vector(tab[c("train", "imp", "test")]), c(41, 41, 21),
      tolerance = testthat_tolerance())
})

test_that("ldasrc() near-optimal set and least disparity", {
  set.seed(9)
  n <- 300
  y <- rbinom(n, 1, 0.4)
  g <- sample(c("a", "b"), n, TRUE)
  p <- cbind(m1 = plogis(qlogis(0.4) + 1.5 * (y - 0.4) + 0.3 * (g == "b")),
             m2 = plogis(qlogis(0.4) + 1.4 * (y - 0.4)),
             m3 = runif(n))
  r <- ldasrc(p, y, g, eps = 0.02, disp = "dp")
  ls <- colMeans((p - y)^2)
  dp <- apply(p >= 0.5, 2, function(d) mean(d[g == "b"]) - mean(d[g == "a"]))
  near <- ls <= min(ls) + 0.02
  expect_equal(r$tab$loss, unname(ls), tolerance = 1e-12)
  expect_equal(r$tab$disp, unname(dp), tolerance = 1e-12)
  expect_identical(r$alt, names(which(near))[which.min(abs(dp[near]))])
})
