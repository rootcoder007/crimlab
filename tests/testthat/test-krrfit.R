# krrfit(): kernel ridge regression against the dense system
# [K + lambda I, 1; 1', 0] [alpha; b] = [y; 0] and against ridge.

krrdense <- function(K, y, lam) {
  n <- length(y)
  M <- rbind(cbind(K + lam * diag(n), 1), c(rep(1, n), 0))
  s <- solve(M, c(y, 0))
  H <- solve(M)[1:n, 1:n]
  list(alpha = s[1:n], b = s[n + 1], fit = drop(K %*% s[1:n] + s[n + 1]),
       df = n - lam * sum(diag(H)))
}

test_that("radial and ANOVA kernels against the dense solution", {
  set.seed(2)
  x <- cbind(rnorm(30), rnorm(30))
  y <- x[, 1] - 2 * x[, 2] + rnorm(30)
  K <- exp(-0.5 * unname(as.matrix(stats::dist(x)))^2)
  f <- krrfit(x, y, "radial", sigma = 0.5, lambda = 2,
              newx = rbind(c(0, 0), c(1, -1)))
  d <- krrdense(K, y, 2)
  expect_equal(f$fit, d$fit, tolerance = 1e-9)
  expect_equal(f$alpha, d$alpha, tolerance = 1e-8)
  expect_equal(f$b, d$b, tolerance = 1e-9)
  expect_equal(f$df, d$df, tolerance = 1e-9)
  kz <- function(z) exp(-0.5 * colSums((t(x) - z)^2))
  expect_equal(f$pred, c(sum(kz(c(0, 0)) * d$alpha), sum(kz(c(1, -1)) *
                 d$alpha)) + d$b, tolerance = 1e-8)
  expect_equal(predict(f, rbind(c(0, 0), c(1, -1))), f$pred,
               tolerance = 1e-10)
  A <- outer(1:30, 1:30, Vectorize(function(i, j) {
    sum(exp(-0.3 * (x[i, ] - x[j, ])^2))^2
  }))
  g <- krrfit(x, y, "anova", sigma = 0.3, degree = 2, lambda = 0.5)
  expect_equal(g$fit, krrdense(A, y, 0.5)$fit, tolerance = 1e-9)
})

test_that("the linear kernel is ridge regression on centred columns", {
  set.seed(2)
  x <- cbind(rnorm(30), rnorm(30))
  y <- x[, 1] - 2 * x[, 2] + rnorm(30)
  f <- krrfit(x, y, "linear", lambda = 2)
  xc <- scale(x, scale = FALSE)
  b <- solve(crossprod(xc) + 2 * diag(2), crossprod(xc, y))
  expect_equal(f$fit, drop(mean(y) + xc %*% b), tolerance = 1e-9)
  dd <- eigen(crossprod(xc))$values
  expect_equal(f$df, 1 + sum(dd / (dd + 2)), tolerance = 1e-9)
})

test_that("df target, GCV, refusals", {
  set.seed(7)
  x <- matrix(runif(60), 30)
  y <- sin(4 * x[, 1]) + rnorm(30, sd = 0.2)
  expect_equal(krrfit(x, y, df = 6)$df, 6, tolerance = 1e-6)
  g <- krrfit(x, y)
  expect_equal(g$gcv, 30 * g$rss / (30 - g$df)^2, tolerance = 1e-10)
  expect_s3_class(g$grid, "data.frame")
  expect_error(krrfit(x, y, "poly"), "kern")
  expect_error(krrfit(x, y, sigma = 0), "sigma")
  expect_error(krrfit(x, y, lambda = 0), "lambda")
  expect_error(krrfit(x, y[-1]), "y")
  expect_error(krrfit(x, y, lambda = 1, df = 3), "not both")
  expect_output(print(g), "radial kernel")
})
