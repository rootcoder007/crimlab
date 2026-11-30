# svmfit(), mlpfit(), bartfx(): hand cases, definitions computed from the
# results, 'e1071' 1.7 and 'nnet' 7.3 (hard-coded and stored), and the exact
# posteriors of conjugate special cases for the sampler.

near <- function(a, b, tol) expect_lt(max(abs(a - b)), tol)

kdat <- function() {
  set.seed(3)
  n <- 150
  x <- matrix(round(rnorm(n * 2), 3), n)
  y <- factor(ifelse(x[, 1]^2 + x[, 2]^2 + rnorm(n, sd = 0.3) > 1.2, "b",
                     "a"))
  list(x = x, y = y)
}

test_that("bartfx: one tree that cannot split is the conjugate model", {
  set.seed(4)
  n <- 25
  x <- cbind(a = runif(n))
  y <- round(rnorm(n, 1, 2), 2)
  f <- bartfx(x, y, ntree = 1, ndpost = 20000, nskip = 500, base = 1e-12,
              seed = 3)
  # the exact posterior means of f and sigma, by integrating over sigma^2
  sc <- diff(range(y))
  ys <- (y - min(y)) / sc - 0.5
  S <- sum(ys)
  Q <- sum(ys^2)
  t2 <- 0.25^2
  lam <- (sd(y) / sc)^2 * qchisq(0.1, 3) / 3
  lp <- function(s2) {
    -2.5 * log(s2) - 3 * lam / (2 * s2) - (n - 1) / 2 * log(s2) -
      0.5 * log(s2 + n * t2) - (Q - t2 * S^2 / (s2 + n * t2)) / (2 * s2)
  }
  g <- exp(seq(log(1e-4), log(10), length.out = 20001))
  lw <- lp(g) + log(g)
  wt <- exp(lw - max(lw))
  em <- sum(wt * t2 * S / (g + n * t2)) / sum(wt)
  es <- sum(wt * sqrt(g)) / sum(wt)
  near(mean(f$fit$est), (em + 0.5) * sc + min(y), 0.012)
  near(mean(f$sigma), es * sc, 0.012)
  expect_true(all(abs(f$fit$est - f$fit$est[1]) < 1e-12))
  # probit: E Phi(c + mu) under the exact posterior of mu
  yb <- rbinom(n, 1, 0.3)
  g2 <- bartfx(x, yb, "binomial", ntree = 1, ndpost = 20000, nskip = 500,
               base = 1e-12, seed = 3)
  c0 <- qnorm(mean(yb))
  h <- function(m) {
    dnorm(m, 0, 1.5) * pnorm(c0 + m)^sum(yb) * pnorm(-(c0 + m))^(n - sum(yb))
  }
  ex <- integrate(function(m) h(m) * pnorm(c0 + m), -10, 10)$value /
    integrate(h, -10, 10)$value
  near(mean(g2$fit$est), ex, 0.003)
  expect_equal(g2$off, c0, tolerance = testthat_tolerance())
})

test_that("bartfx: without information the trees follow the prior", {
  # weights near 0: the likelihood is flat, so a tree is a single leaf with
  # the prior probability 1 - base
  set.seed(5)
  x <- cbind(a = runif(200))
  f <- bartfx(x, rnorm(200), w = rep(1e-12, 200), ntree = 1, ndpost = 20000,
              nskip = 100, base = 0.5, numcut = 9, seed = 2)
  one <- apply(f$dtr, 1L, function(v) diff(range(v)) < 1e-12)
  near(mean(one), 0.5, 0.02)
})

test_that("bartfx: summaries from the draws, a step, seeds, refusals", {
  set.seed(2)
  n <- 200
  x <- cbind(a = runif(n), b = runif(n))
  mu <- 2 * (x[, 1] > 0.5)
  y <- mu + rnorm(n, sd = 0.3)
  f <- bartfx(x, y, ntree = 50, ndpost = 400, nskip = 200, level = 0.9,
              newx = x[1:5, ])
  near(f$fit$est, colMeans(f$dtr), 1e-12)
  near(f$fit$lo, apply(f$dtr, 2, quantile, 0.05, names = FALSE), 1e-12)
  near(f$pred$est, f$fit$est[1:5], 1e-12)
  expect_lt(sqrt(mean((f$fit$est - mu)^2)), 0.2)
  expect_gt(mean(f$fit$lo < mu & mu < f$fit$hi), 0.8)
  expect_identical(bartfx(x, y, ntree = 5, ndpost = 20, seed = 9)$dtr,
                   bartfx(x, y, ntree = 5, ndpost = 20, seed = 9)$dtr)
  expect_output(print(f), "50 trees, 400 draws")
  expect_error(bartfx(x, rep(1, n)), "`y` is constant")
  expect_error(bartfx(x, y, base = 1), "strictly between")
  expect_error(bartfx(x, y, "binomial"), "two classes")
})
