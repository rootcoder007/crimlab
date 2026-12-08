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

test_that("maximum likelihood matches lme4 on an unbalanced design", {
  # lme4::lmer(y ~ x + (1 | g), un, REML = FALSE), lme4 2.0.1: the profiled
  # ML deviance has n where r'V^-1 r / sigma^2 is, at its maximum
  un <- strong[-c(1:5, 30:33, 100), ]
  fit <- hlmfit(y ~ x + (1 | g), un, REML = FALSE)
  expect_identical(unname(fit$coefficients),
                   c(0.63067678183472731, 1.9885877831769312), tolerance = 1e-6)
  expect_identical(unname(fit$se),
                   c(0.51875692440747401, 0.02455689633676662),
                   tolerance = 1e-6)
  expect_identical(c(fit$sigma_b, fit$sigma_e),
                   c(2.3175908994676018, 0.27871760844955318), tolerance = 1e-6)
  expect_identical(fit$logLik, -83.524873548190897, tolerance = 1e-8)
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

test_that("random terms it cannot fit are refused, never dropped", {
  d <- strong
  d$b <- rep(1:4, length.out = 160)
  one <- "fits one random intercept"
  expect_error(hlmfit(y ~ x + (x | g), d), one)
  expect_error(hlmfit(y ~ x + (0 + x | g), d), "random slopes")
  expect_error(hlmfit(y ~ x + (1 | g) + (1 | b), d), "2 random terms")
  expect_error(hlmfit(y ~ x + (1 | g / b), d), "nested or crossed")
  expect_error(hlmfit(y ~ x + (1 | g:b), d), "nested or crossed")
  expect_error(hlmfit(y ~ x + (1 || g), d), one)
})

test_that("a formula with no fixed term fits the intercept", {
  a <- hlmfit(y ~ (1 | g), strong)
  b <- hlmfit(y ~ 1 + (1 | g), strong)
  expect_identical(a, b)
  expect_named(a$coefficients, "(Intercept)")
})

test_that("a single group is refused", {
  d <- strong
  d$g <- 1
  expect_error(hlmfit(y ~ x + (1 | g), d), "at least two groups")
})

test_that("the printed form reports both variance components", {
  expect_output(print(hlmfit(y ~ x + (1 | g), strong)), "sd\\(group\\)")
})
