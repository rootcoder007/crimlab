# SPDX-License-Identifier: GPL-3.0-or-later

weak <- local({
  set.seed(4)
  g <- rep(1:20, each = 8)
  x <- stats::rnorm(160)
  data.frame(g = g, x = x,
             y = 1 + 2 * x + stats::rnorm(160, sd = 1))
})

strong <- local({
  set.seed(5)
  g <- rep(1:20, each = 8)
  x <- stats::rnorm(160)
  u <- rep(stats::rnorm(20, sd = 2), each = 8)
  data.frame(g = g, x = x, y = 1 + 2 * x + u + stats::rnorm(160, sd = 0.3))
})

test_that("with no group effect the fit is ordinary least squares", {
  fit <- hlmfit(y ~ x + (1 | g), weak)
  ols <- stats::lm(y ~ x, weak)
  expect_identical(unname(fit$coefficients), unname(stats::coef(ols)),
               tolerance = 2e-2)
  expect_lt(fit$sigma_b, 0.5)
})

test_that("a strong group effect is separated from the residual", {
  fit <- hlmfit(y ~ x + (1 | g), strong)
  expect_gt(fit$sigma_b, 1)
  expect_lt(fit$sigma_e, 0.6)
})

test_that("ignoring clustering understates the error of a group-level term", {
  # a covariate that is constant within a group is the case where the
  # ordinary least squares standard error is too small, because it counts
  # twenty groups as if they were 160 independent observations
  d <- local({
    set.seed(6)
    g <- rep(1:20, each = 8)
    z <- rep(stats::rnorm(20), each = 8)
    data.frame(g = g, z = z,
               y = 1 + 2 * z + rep(stats::rnorm(20, sd = 1), each = 8) +
                 stats::rnorm(160, sd = 0.3))
  })
  fit <- hlmfit(y ~ z + (1 | g), d)
  ols <- summary(stats::lm(y ~ z, d))$coefficients[, "Std. Error"]
  expect_gt(fit$se[2L], ols[2L])
})

test_that("the slope is recovered", {
  fit <- hlmfit(y ~ x + (1 | g), strong)
  expect_identical(unname(fit$coefficients), c(1, 2), tolerance = 0.15)
})

test_that("REML and ML agree closely on a balanced design", {
  a <- hlmfit(y ~ x + (1 | g), strong, REML = TRUE)
  b <- hlmfit(y ~ x + (1 | g), strong, REML = FALSE)
  expect_identical(a$coefficients, b$coefficients, tolerance = 1e-3)
  expect_false(b$REML)
})

test_that("missing rows are dropped, not silently zero", {
  d <- strong
  d$y[1] <- NA
  fit <- hlmfit(y ~ x + (1 | g), d)
  expect_identical(fit$n, 159L)
})

test_that("a formula without a random term is refused", {
  expect_error(hlmfit(y ~ x, strong), "random intercept")
  expect_error(hlmfit("y ~ x", strong), "must be a formula")
})

test_that("the printed form reports both variance components", {
  expect_output(print(hlmfit(y ~ x + (1 | g), strong)), "sd\\(group\\)")
})
