# optbs(): the optimism recomputed by a loop written here with the same
# draws, its expectation for the mean and squared error derived by hand,
# a model that cannot overfit, failures and refusals.

test_that("the optimism is the mean over resamples of the definition", {
  set.seed(1)
  d <- data.frame(x = rnorm(40))
  d$y <- 1 + d$x + rnorm(40)
  fit <- function(d) stats::lm(y ~ x, d)
  perf <- function(m, d) {
    c(mse = mean((d$y - stats::predict(m, d))^2),
      r2 = stats::cor(d$y, stats::predict(m, d))^2)
  }
  r <- optbs(fit, perf, d, nboot = 30, seed = 7)
  expect_s3_class(r, "optbs")
  set.seed(7)
  o <- t(vapply(1:30, function(b) {
    i <- sample.int(40, 40, replace = TRUE)
    m <- fit(d[i, ])
    perf(m, d[i, ]) - perf(m, d)
  }, numeric(2)))
  a <- perf(fit(d), d)
  expect_equal(unname(r$rep), unname(o), tolerance = 1e-14)
  expect_equal(r$perf$app, unname(a), tolerance = 1e-14)
  expect_equal(r$perf$opt, unname(colMeans(o)), tolerance = 1e-14)
  expect_equal(r$perf$corr, unname(a - colMeans(o)), tolerance = 1e-14)
  expect_equal(r$perf$se, unname(apply(o, 2, sd) / sqrt(30)),
               tolerance = 1e-14)
  expect_identical(r$perf$measure, c("mse", "r2"))
  expect_equal(r$nok, 30, tolerance = testthat_tolerance())
  # the least squares fit looks better on its own cases
  expect_lt(r$perf$opt[1], 0)
  expect_output(print(r), "30 of 30 resamples")
})

test_that("the mean and squared error: expected optimism -2 s^2 / n", {
  # O_b = s*^2 - (s^2 + (ybar - ybar*)^2), whose bootstrap expectation is
  # s^2 (n - 1) / n - s^2 - s^2 / n = -2 s^2 / n, s^2 = mean((y - ybar)^2)
  y <- c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3)
  d <- data.frame(y = y)
  fit <- function(d) mean(d$y)
  perf <- function(m, d) mean((d$y - m)^2)
  r <- optbs(fit, perf, d, nboot = 4000, seed = 3)
  s2 <- mean((y - mean(y))^2)
  expect_equal(r$perf$app, s2, tolerance = 1e-14)
  expect_lt(abs(r$perf$opt + 2 * s2 / 10), 4 * r$perf$se)
})

test_that("a model that cannot overfit has optimism 0", {
  set.seed(2)
  d <- data.frame(y = rbinom(50, 1, 0.3))
  fit <- function(d) mean(d$y)
  # the AUC of a constant score is 1/2 on any cases with both outcomes
  auc <- function(m, d) {
    s <- rep(m, nrow(d))
    p <- outer(s[d$y == 1], s[d$y == 0], "-")
    mean((p > 0) + 0.5 * (p == 0))
  }
  r <- optbs(fit, auc, d, nboot = 50, seed = 1)
  expect_equal(r$perf$opt, 0, tolerance = testthat_tolerance())
  expect_equal(r$perf$corr, 0.5)
  # matrices work as data
  m <- cbind(y = d$y)
  r2 <- optbs(function(d) mean(d[, "y"]),
              function(f, d) mean((d[, "y"] - f)^2), m, nboot = 5, seed = 1)
  expect_equal(r2$nok, 5, tolerance = testthat_tolerance())
})

test_that("failed resamples are dropped and counted; refusals", {
  d <- data.frame(y = c(1, 2, 3, 4, 100))
  fit <- function(d) {
    if (max(d$y) < 100) stop("no outlier")
    mean(d$y)
  }
  perf <- function(m, d) mean(abs(d$y - m))
  r <- optbs(fit, perf, d, nboot = 40, seed = 5)
  expect_lt(r$nok, 40)
  expect_gt(r$nok, 0)
  expect_equal(sum(is.na(r$rep[, 1])), 40 - r$nok,
      tolerance = testthat_tolerance())
  expect_equal(r$perf$opt, mean(r$rep[!is.na(r$rep[, 1]), 1]),
               tolerance = 1e-14)
  expect_error(optbs(function(d) stop("x"), perf, d, nboot = 2),
               "x")
  expect_error(optbs(fit, perf, d[0, , drop = FALSE]),
               "`data` must hold at least one case")
  expect_error(optbs(1, perf, d), "`fit` must be a function")
  expect_error(optbs(fit, "a", d), "`perf` must be a function")
  expect_error(optbs(fit, perf, d$y), "`data` must be a data frame")
  expect_error(optbs(fit, perf, d, nboot = 0), "`nboot` must be between 1")
  expect_error(optbs(fit, function(m, d) "a", d),
               "`perf` must return finite numbers")
  expect_error(optbs(function(d) 1, function(m, d) {
    if (nrow(unique(d)) < 5) stop("short") else 1
  }, d, nboot = 3, seed = 1), "failed in every resample")
  # the caller's random stream is left as it was
  set.seed(9)
  u <- runif(1)
  set.seed(9)
  optbs(fit, perf, d, nboot = 3, seed = 1)
  expect_equal(runif(1), u, tolerance = testthat_tolerance())
})
