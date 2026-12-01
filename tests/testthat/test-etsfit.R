# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

test_that("the ETS recursion is simple, Holt and seasonal smoothing", {
  y <- c(10, 12, 11, 13, 12, 14, 13, 15)
  r <- .etsrun(y, 1, "A", "N", "N", c(0.3, NA, NA, NA), 10, 0, 0)
  l <- 10
  f <- numeric(8)
  for (i in 1:8) {
    f[i] <- l
    l <- l + 0.3 * (y[i] - l)
  }
  expect_equal(r$fit, f, tolerance = 1e-12)
  expect_equal(r$l, l, tolerance = 1e-12)
  s2 <- sum((y - f)^2) / 8
  expect_equal(r$m2l, 8 * log(2 * pi * s2) + 8, tolerance = 1e-12)
  # Holt, damped: l_t = B + a e, b_t = phi b + beta e
  r2 <- .etsrun(y, 1, "A", "A", "N", c(0.4, 0.1, NA, 0.9), 10, 1, 0)
  l <- 10
  b <- 1
  for (i in 1:8) {
    bb <- l + 0.9 * b
    ep <- y[i] - bb
    l <- bb + 0.4 * ep
    b <- 0.9 * b + 0.1 * ep
  }
  expect_equal(c(r2$l, r2$b), c(l, b), tolerance = 1e-12)
  # multiplicative error and season: the likelihood adds 2 sum log mu
  s0 <- c(0.9, 1.1)
  r3 <- .etsrun(y, 2, "M", "N", "M", c(0.2, NA, 0.1, NA), 12, 0, s0)
  l <- 12
  s <- s0
  lr <- 0
  e <- numeric(8)
  for (i in 1:8) {
    j <- (i - 1) %% 2 + 1
    mu <- l * s[j]
    e[i] <- (y[i] - mu) / mu
    lr <- lr + log(mu)
    l <- l * (1 + 0.2 * e[i])
    s[j] <- s[j] * (1 + 0.1 * e[i])
  }
  expect_equal(r3$res, e, tolerance = 1e-12)
  expect_equal(r3$m2l, 8 * log(2 * pi * sum(e^2) / 8) + 8 + 2 * lr,
               tolerance = 1e-12)
})

test_that("etsfit computes its criteria and chooses a seasonal model", {
  set.seed(1)
  y <- 50 + 0.4 * (1:72) + 8 * sin(2 * pi * (1:72) / 12) +
    rnorm(72, 0, 2)
  e <- etsfit(y, per = 12, h = 12, nsim = 200, seed = 1)
  expect_match(e$model, "^ETS\\(.,.*,[AM]\\)$")
  expect_equal(e$aic, -2 * e$loglik + 2 * e$k, tolerance = 1e-12)
  expect_equal(e$aicc, e$aic + 2 * e$k * (e$k + 1) / (72 - e$k - 1),
               tolerance = 1e-12)
  expect_equal(e$bic, -2 * e$loglik + e$k * log(72), tolerance = 1e-12)
  expect_equal(e$aicc, min(e$tab$aicc), tolerance = testthat_tolerance())
  expect_equal(nrow(e$fc), 12L, tolerance = testthat_tolerance())
  expect_true(all(e$fc$lo <= e$fc$mean & e$fc$mean <= e$fc$hi))
  expect_identical(etsfit(y, per = 12, h = 12, nsim = 200, seed = 1)$fc,
                   e$fc)
  expect_output(print(e), "chosen by aicc")
})

test_that("etsfit forecasts, restricted families and refusals", {
  set.seed(2)
  y <- 20 + rnorm(40)
  a <- etsfit(y, model = "ANN", h = 5, nsim = 100, seed = 4)
  expect_identical(a$model, "ETS(A,N,N)")
  expect_equal(a$fc$mean, rep(a$last$l, 5), tolerance = 1e-12)
  expect_equal(nrow(a$tab), 1L, tolerance = testthat_tolerance())
  d <- etsfit(y, model = "AZN", damped = TRUE, h = 2, nsim = 50, seed = 1)
  expect_identical(d$model, "ETS(A,Ad,N)")
  expect_gte(d$par[["phi"]], 0.8)
  expect_lte(d$par[["phi"]], 0.98)
  expect_false(any(grepl("M", fixed = TRUE, x = etsfit(y - 25, h = 1, nsim = 10,
                                     seed = 1)$tab$model)))
  expect_error(etsfit(y - 25, model = "MNN"), "no model fits")
  expect_error(etsfit(y, model = "AAM", per = 4), "no model fits")
  expect_error(etsfit(y, model = "XNN"), "three letters")
  expect_error(etsfit(1:3), "at least 4")
  expect_error(etsfit(y, ic = "hq"), "ic")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_named(plot(a), c("h", "mean", "lo", "hi"))
})
