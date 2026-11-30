# splfit(type = "ss"): the exact smoothing spline against its dense form
# f = (W + lambda K)^-1 W ybar, K = Q R^-1 Q', and smooth.spline().

ssdense <- function(x, y, lam) {
  u <- sort(unique(x))
  m <- length(u)
  h <- diff(u)
  W <- as.vector(table(factor(x, levels = u)))
  yb <- as.vector(tapply(y, factor(x, levels = u), mean))
  Q <- matrix(0, m, m - 2)
  R <- matrix(0, m - 2, m - 2)
  for (j in 1:(m - 2)) {
    Q[j:(j + 2), j] <- c(1 / h[j], -1 / h[j] - 1 / h[j + 1], 1 / h[j + 1])
    R[j, j] <- (h[j] + h[j + 1]) / 3
    if (j < m - 2) R[j, j + 1] <- R[j + 1, j] <- h[j + 1] / 6
  }
  S <- solve(diag(W) + lam * Q %*% solve(R) %*% t(Q))
  f <- drop(S %*% (W * yb))
  list(f = f[match(x, u)], df = sum(diag(S) * W), v = diag(S)[match(x, u)])
}

test_that("the fit, df and standard errors at a given lambda", {
  set.seed(3)
  x <- round(runif(30, 0, 10), 1)
  y <- sin(x) + rnorm(30, sd = 0.3)
  s <- splfit(y, x, "ss", lambda = 0.7)
  d <- ssdense(x, y, 0.7)
  expect_equal(s$fit$fit, d$f, tolerance = 1e-9)
  expect_equal(s$edf, d$df, tolerance = 1e-9)
  rss <- sum((y - d$f)^2)
  sig <- sqrt(rss / (30 - d$df))
  expect_equal(s$sigma, sig, tolerance = 1e-9)
  expect_equal(s$fit$se, sig * sqrt(d$v), tolerance = 1e-8)
  tq <- qt(0.975, 30 - d$df)
  expect_equal(s$fit$hi, d$f + tq * sig * sqrt(d$v), tolerance = 1e-8)
  expect_equal(s$lambda, 0.7)
})

test_that("df and GCV against smooth.spline(all.knots = TRUE)", {
  set.seed(3)
  x <- round(runif(30, 0, 10), 1)
  y <- sin(x) + rnorm(30, sd = 0.3)
  s <- splfit(y, x, "ss", df = 6, newx = c(2.5, -1, 11))
  expect_equal(s$edf, 6, tolerance = 1e-8)
  r <- stats::smooth.spline(x, y, all.knots = TRUE, df = 6)
  expect_equal(s$fit$fit, predict(r, x)$y, tolerance = 1e-4)
  expect_equal(s$pred$fit, predict(r, c(2.5, -1, 11))$y, tolerance = 1e-4)
  expect_true(all(is.na(s$pred$se)))
  g <- splfit(y, x, "ss")
  expect_s3_class(g$gcv, "data.frame")
  r <- stats::smooth.spline(x, y, all.knots = TRUE, cv = FALSE)
  expect_equal(g$edf, r$df, tolerance = 0.01, scale = 1)
  gc <- function(f) 30 * sum((y - f$fit$fit)^2) / (30 - f$edf)^2
  expect_lte(gc(g), gc(splfit(y, x, "ss", df = r$df)) + 1e-10)
})

test_that("edges: interpolation, a straight line, ties, refusals", {
  x <- c(1, 2, 4, 7)
  y <- c(3, 1, 4, 1)
  s <- splfit(y, x, "ss", lambda = 0)
  expect_equal(s$fit$fit, y, tolerance = 1e-10)
  expect_equal(s$edf, 4, tolerance = 1e-10)
  b <- splfit(2 + 3 * x, x, "ss", lambda = 5, newx = c(0, 10))
  expect_equal(b$fit$fit, 2 + 3 * x, tolerance = 1e-10)
  expect_equal(b$pred$fit, c(2, 32), tolerance = 1e-10)
  t2 <- splfit(c(1, 3, 2, 5, 4), c(1, 1, 2, 3, 4), "ss", lambda = 1)
  expect_equal(t2$fit$fit[1], t2$fit$fit[2], tolerance = testthat_tolerance())
  expect_error(splfit(1:2, 1:2, "ss"), "three distinct")
  expect_error(splfit(y, x, "ss", df = 1), "df")
  expect_error(splfit(y, x, "ss", lambda = 1, df = 3), "not both")
  expect_error(splfit(y, x, "ss", lambda = -1), "lambda")
})
