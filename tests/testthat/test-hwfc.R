# Holt-Winters against stats::HoltWinters() at fixed parameters.

mk <- function(seed, n = 24 * 6, f = 24) {
  set.seed(seed)
  t <- seq_len(n)
  40 + 0.05 * t + 10 * sin(2 * pi * t / f) + rnorm(n, 0, 2)
}

test_that("additive: recursion, coefficients and intervals as stats", {
  y <- mk(1)
  r <- hwfc(y, 24, h = 30, alpha = 0.4, beta = 0.05, gamma = 0.3)
  expect_output(print(r))
  s <- stats::HoltWinters(ts(y, frequency = 24), alpha = 0.4, beta = 0.05,
                          gamma = 0.3)
  expect_equal(r$sse, s$SSE, tolerance = 1e-10)
  expect_equal(unname(r$coef), unname(s$coefficients), tolerance = 1e-10)
  p <- predict(s, 30, prediction.interval = TRUE, level = 0.95)
  expect_equal(r$fc$fit, as.vector(p[, "fit"]), tolerance = 1e-10)
  expect_equal(r$fc$hi, as.vector(p[, "upr"]), tolerance = 1e-10)
  expect_equal(r$fc$lo, as.vector(p[, "lwr"]), tolerance = 1e-10)
  expect_equal(r$fit, as.vector(s$fitted[, "xhat"]), tolerance = 1e-10)
})

test_that("multiplicative and without trend, as stats", {
  y <- mk(2) + 20
  r <- hwfc(y, 24, "multiplicative", h = 10, alpha = 0.2, beta = 0.1,
            gamma = 0.2)
  s <- stats::HoltWinters(ts(y, frequency = 24), alpha = 0.2, beta = 0.1,
                          gamma = 0.2, seasonal = "multiplicative")
  expect_equal(r$sse, s$SSE, tolerance = 1e-10)
  p <- predict(s, 10, prediction.interval = TRUE)
  expect_equal(r$fc$fit, as.vector(p[, "fit"]), tolerance = 1e-10)
  expect_true(all(r$fc$lo < r$fc$fit & r$fc$fit < r$fc$hi))
  # the same seed gives the same limits; the caller's stream is untouched
  set.seed(5)
  u <- runif(1)
  set.seed(5)
  r2 <- hwfc(y, 24, "multiplicative", h = 10, alpha = 0.2, beta = 0.1,
             gamma = 0.2)
  expect_identical(runif(1), u)
  expect_identical(r2$fc, r$fc)
  r0 <- hwfc(y, 24, h = 5, alpha = 0.3, gamma = 0.2, trend = FALSE)
  s0 <- stats::HoltWinters(ts(y, frequency = 24), alpha = 0.3, beta = FALSE,
                           gamma = 0.2)
  expect_equal(r0$sse, s0$SSE, tolerance = 1e-10)
  expect_equal(r0$fc$fit, as.vector(predict(s0, 5)), tolerance = 1e-10)
})

test_that("estimated parameters reach at most the SSE of stats", {
  y <- mk(3)
  r <- hwfc(y, 24)
  s <- stats::HoltWinters(ts(y, frequency = 24))
  expect_true(r$conv)
  expect_lte(r$sse, s$SSE * (1 + 1e-6))
  # the SSE at the estimate is the recursion's at those parameters
  q <- hwfc(y, 24, alpha = r$par[[1]], beta = r$par[[2]],
            gamma = r$par[[3]])
  expect_equal(q$sse, r$sse, tolerance = 1e-12)
  # one parameter fixed, two free
  r2 <- hwfc(y, 24, alpha = 0.5)
  expect_identical(r2$par[["alpha"]], 0.5)
})

test_that("the variance formula of the additive interval by hand", {
  y <- mk(4)
  r <- hwfc(y, 24, h = 26, alpha = 0.4, beta = 0.1, gamma = 0.2)
  s2 <- sum((r$res - mean(r$res))^2) / (length(r$res) - 1)
  psi <- function(j) 0.4 * (1 + j * 0.1) + (j %% 24 == 0) * 0.2 * 0.6
  v26 <- s2 * (1 + sum(psi(1:25)^2))
  expect_equal(r$fc$hi[26] - r$fc$fit[26], qnorm(0.975) * sqrt(v26),
               tolerance = 1e-12)
})

test_that("refusals in words", {
  expect_error(hwfc(1:10, 24), "at least 2 `per` \\+ 2 = 50 values")
  expect_error(hwfc(c(0, 1:60), 4, "multiplicative"), "no 0")
  expect_error(hwfc(1:60, 1), "`per` must be between|`per` must be at least 2")
  expect_error(hwfc(1:60, 4, alpha = 0), "`alpha` must be above 0")
  expect_error(hwfc(1:60, 4, gamma = 2), "`gamma` must be between 0 and 1")
  expect_error(hwfc(1:60, 4, type = "x"), "`type` must be one of")
})

test_that("multiplicative intervals cover at their nominal levels", {
  # series drawn from the model the paths simulate: the recursion with
  # normal one-step errors, from known states and parameters
  f <- 4
  gen <- function(n, sd) {
    lv <- 50
    b <- 0.2
    s <- c(0.8, 1.1, 1.3, 0.8)
    y <- numeric(n)
    for (t in seq_len(n)) {
      i <- (t - 1) %% f + 1
      y[t] <- (lv + b) * s[i] + rnorm(1, 0, sd)
      l1 <- 0.3 * y[t] / s[i] + 0.7 * (lv + b)
      b <- 0.1 * (l1 - lv) + 0.9 * b
      s[i] <- 0.2 * y[t] / l1 + 0.8 * s[i]
      lv <- l1
    }
    y
  }
  set.seed(21)
  hit <- matrix(NA, 300, 2)
  for (k in seq_len(300)) {
    y <- gen(64, 2)
    a <- hwfc(y[1:60], f, "multiplicative", h = 4, alpha = 0.3, beta = 0.1,
              gamma = 0.2, level = 0.8, nsim = 400, seed = k)$fc
    c95 <- hwfc(y[1:60], f, "multiplicative", h = 4, alpha = 0.3,
                beta = 0.1, gamma = 0.2, level = 0.95, nsim = 400,
                seed = k)$fc
    hit[k, ] <- c(mean(a$lo <= y[61:64] & y[61:64] <= a$hi),
                  mean(c95$lo <= y[61:64] & y[61:64] <= c95$hi))
  }
  cv <- colMeans(hit)
  expect_lt(abs(cv[1] - 0.8), 0.05)
  expect_lt(abs(cv[2] - 0.95), 0.03)
})
