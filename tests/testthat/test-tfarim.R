# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

test_that("tfarim with (0, 0, 0) inputs is regression with ARIMA errors", {
  set.seed(11)
  n <- 150
  x <- rnorm(n)
  y <- 3 + 2 * x + stats::arima.sim(list(ar = 0.6, ma = 0.3), n)
  m <- tfarim(y, x, order = c(1, 0, 1))
  expect_output(print(m))
  a <- stats::arima(y, order = c(1, 0, 1), xreg = x, method = "CSS")
  cf <- stats::setNames(m$coef$est, m$coef$term)
  expect_equal(cf[["x1.w0"]], unname(a$coef["x"]), tolerance = 1e-3)
  expect_equal(cf[["ar1"]], unname(a$coef["ar1"]), tolerance = 1e-3)
  expect_equal(cf[["ma1"]], unname(a$coef["ma1"]), tolerance = 1e-3)
  expect_equal(cf[["mu"]], unname(a$coef["intercept"]), tolerance = 1e-3)
  # differenced noise, no mean
  yd <- cumsum(y - 3)
  m2 <- tfarim(yd, x, order = c(1, 1, 0))
  a2 <- stats::arima(yd, order = c(1, 1, 0), xreg = x, method = "CSS")
  expect_equal(m2$coef$est, unname(a2$coef[c("x", "ar1")])[c(1, 2)],
               tolerance = 1e-3)
})

test_that("tfarim recovers a gradual intervention and its CSS literally", {
  set.seed(3)
  n <- 200
  st <- as.numeric(seq_len(n) >= 101)
  u <- as.numeric(stats::filter(5 * st, 0.6, method = "recursive"))
  y <- 20 + u + rnorm(n)
  m <- tfarim(y, st, tf = c(1, 0, 0), xnew = matrix(1, 4, 1))
  cf <- stats::setNames(m$coef$est, m$coef$term)
  expect_equal(cf[["x1.w0"]], 5, tolerance = 0.15)
  expect_equal(cf[["x1.d1"]], 0.6, tolerance = 0.1)
  # the effect path and the residuals from the definitions
  ue <- as.numeric(stats::filter(cf[["x1.w0"]] * st, cf[["x1.d1"]],
                                 method = "recursive"))
  expect_equal(m$eff[, 1], ue, tolerance = 1e-10)
  expect_equal(m$res, y - cf[["mu"]] - ue, tolerance = 1e-10)
  expect_equal(m$sse, sum(m$res^2), tolerance = 1e-12)
  # the long-run effect: the forecasts approach mu + w0 / (1 - d1)
  uf <- ue[n]
  for (i in 1:4) uf <- cf[["x1.d1"]] * uf + cf[["x1.w0"]]
  expect_equal(m$fc$mean[4], cf[["mu"]] + uf, tolerance = 1e-10)
  expect_equal(m$fc$se, rep(sqrt(m$sigma2), 4), tolerance = 1e-12)
  expect_true(all(m$coef$se > 0))
  expect_output(print(m), "ARIMA\\(0,0,0\\)")
})

test_that("tfarim forecasts of pure ARIMA noise use psi weights", {
  set.seed(8)
  y <- cumsum(stats::arima.sim(list(ar = 0.5), 120))
  m <- tfarim(y, order = c(1, 1, 0), xnew = matrix(0, 3, 0))
  ph <- m$coef$est[1]
  # psi of 1 / ((1 - phi B)(1 - B)): 1, 1 + phi, 1 + phi + phi^2
  ps <- c(1, 1 + ph, 1 + ph + ph^2)
  expect_equal(m$fc$se, sqrt(m$sigma2 * cumsum(ps^2)), tolerance = 1e-12)
  w <- diff(y)
  n <- 120
  w1 <- ph * w[n - 1]
  w2 <- ph * w1
  expect_equal(m$fc$mean[1:2], c(y[n] + w1, y[n] + w1 + w2),
               tolerance = 1e-10)
})

test_that("tfarim refuses impossible inputs and plots", {
  expect_error(tfarim(1:20, order = c(1, 0)), "c\\(p, d, q\\)")
  expect_error(tfarim(1:20, order = c(0, 1, 0), mean = TRUE), "d` = 0")
  expect_error(tfarim(1:20, x = 1:10), "a row per value")
  expect_error(tfarim(1:20, x = 1:20, tf = rbind(c(0, 0, 0), c(1, 0, 0))),
               "per input")
  expect_error(tfarim(1:5, order = c(3, 0, 0)), "too short")
  set.seed(1)
  m <- tfarim(rnorm(40) + 1:40 / 10, x = as.numeric(1:40 > 20))
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_equal(dim(plot(m)), c(40L, 1L), tolerance = testthat_tolerance())
})
