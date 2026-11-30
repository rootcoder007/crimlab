# blproj(): coefficients and the HC3 covariance against a hand
# computation on three rows and the formula written out, lm() and
# sandwich's HC3 (stored), recovery of a known linear effect, and the
# refusals.

test_that("blproj: three rows by hand", {
  # scores 1, 2, 4 on a = 0, 1, 2: slope 1.5, intercept 5/6; leverages
  # 5/6, 1/3, 5/6; u / (1 - h) = 1, -1/2, 1; HC3 = [0.75 -0.5; -0.5 0.5]
  r <- blproj(cbind(a = 0:2), score = c(1, 2, 4))
  expect_s3_class(r, "blproj")
  expect_identical(r$coef$term, c("(Intercept)", "a"))
  expect_equal(r$coef$est, c(5 / 6, 1.5), tolerance = 1e-13)
  expect_equal(unname(r$vcov), matrix(c(0.75, -0.5, -0.5, 0.5), 2),
               tolerance = 1e-13)
  expect_equal(r$coef$se, sqrt(c(0.75, 0.5)), tolerance = 1e-13)
  expect_identical(r$df, 1L)
  expect_equal(r$coef$t, c(5 / 6, 1.5) / sqrt(c(0.75, 0.5)),
               tolerance = 1e-13)
  expect_equal(r$coef$p, 2 * pt(-r$coef$t, 1), tolerance = 1e-13)
  expect_equal(r$coef$hi, r$coef$est + qt(0.975, 1) * r$coef$se,
               tolerance = 1e-13)
})

test_that("blproj: the formulas written out, lm() and sandwich", {
  set.seed(3)
  n <- 60
  x <- cbind(u = rnorm(n), v = rexp(n))
  d <- rbinom(n, 1, 0.4)
  y <- x[, 1] + d * (1 + x[, 2]) + rnorm(n)
  m1 <- x[, 1] + 1.2
  m0 <- 0.8 * x[, 1]
  ps <- plogis(0.3 * x[, 1])
  g <- m1 - m0 + d * (y - m1) / ps - (1 - d) * (y - m0) / (1 - ps)
  r <- blproj(x, y, d, m1, m0, ps, level = 0.9)
  a <- cbind(1, x)
  b <- solve(crossprod(a), crossprod(a, g))
  u <- as.vector(g - a %*% b)
  h <- diag(a %*% solve(crossprod(a)) %*% t(a))
  v <- solve(crossprod(a)) %*% crossprod(a * (u / (1 - h))) %*%
    solve(crossprod(a))
  expect_equal(r$coef$est, as.vector(b), tolerance = 1e-10)
  expect_equal(unname(r$vcov), unname(v), tolerance = 1e-10)
  expect_equal(r$coef$lo,
               as.vector(b) - qt(0.95, n - 3) * unname(sqrt(diag(v))),
               tolerance = 1e-10)
  f <- lm(g ~ x)
  expect_equal(r$coef$est, unname(coef(f)), tolerance = 1e-10)
  # the same from scores in either form, a data frame, and other rows
  expect_equal(blproj(as.data.frame(x), score = g)$coef$est, r$coef$est,
      tolerance = testthat_tolerance())
  expect_equal(blproj(x, score = cbind(0, g))$vcov, r$vcov,
      tolerance = testthat_tolerance())
  o <- sample(n)
  expect_equal(blproj(x[o, ], score = g[o])$coef$se, r$coef$se,
               tolerance = 1e-10)
  # the constant alone: the mean score, HC3 = sum(u^2/(1-1/n)^2)/n^2
  r0 <- blproj(score = g)
  expect_equal(r0$coef$est, mean(g), tolerance = testthat_tolerance())
  expect_equal(r0$coef$se, sqrt(sum((g - mean(g))^2) / (n - 1)^2),
      tolerance = testthat_tolerance())
  # the HC3 covariance of sandwich's vcovHC() for lm(g ~ x), stored in
  # ref/blproj.txt by dev/ref/blproj.R
  s <- refget("blproj")
  expect_equal(sum(g), s$inp, tolerance = 1e-12, info = "inputs changed")
  expect_equal(unname(r$vcov), s$hc3, tolerance = 1e-10)
})

test_that("blproj: recovers a linear effect", {
  set.seed(4)
  n <- 3000
  x <- cbind(a = rnorm(n), b = runif(n))
  ps <- plogis(0.5 * x[, 1])
  d <- rbinom(n, 1, ps)
  y <- x[, 1] + d * (1 + 2 * x[, 2] - x[, 1]) + rnorm(n)
  # outcome models deliberately wrong, propensity right: still unbiased
  r <- blproj(x, y, d, m1 = 2 + 0 * y, m0 = 0 * y, ps = ps)
  expect_true(all(abs(r$coef$est - c(1, -1, 2)) < 3.5 * r$coef$se))
  expect_true(all(r$coef$se < 0.35))
})

test_that("blproj: refusals", {
  g <- c(1, 2, 4, 3, 5)
  x <- cbind(a = 1:5, b = c(2, 4, 6, 8, 10))
  expect_error(blproj(x, score = g),
               "blproj: column `b` is constant or a combination")
  expect_error(blproj(cbind(k = rep(3, 5)), score = g),
               "blproj: column `k` is constant or a combination")
  expect_error(blproj(cbind(a = 1:4), score = g),
               "blproj: `x` must have one row per observation, 5")
  expect_error(blproj(cbind(a = c(0, 0, 0, 0, 1)), score = g),
               "blproj: row 5 alone determines a coefficient")
  expect_error(blproj(cbind(a = c(1, NA, 3, 4, 5)), score = g),
               "blproj: `x` must be finite, with no missing values")
  expect_error(blproj(data.frame(a = letters[1:5]), score = g),
               "blproj: column `a` of `x` is not numeric")
  expect_error(blproj(cbind(a = 1:2), score = c(1, 2)),
               "blproj: 2 rows cannot fit 2 coefficients")
  expect_error(blproj(x, score = cbind(g, g, g)),
               "blproj: `score` must have two columns")
  expect_error(blproj(x), "blproj: `y` must be numeric, got NULL")
  expect_output(print(blproj(cbind(a = 1:5), score = g)),
                "blproj: best linear projection")
})
