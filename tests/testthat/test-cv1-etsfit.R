# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# etsfit(): the checks of `model` and `level`, a series too short for any
# criterion, and the recursions of each pairing of error and season

cvets <- function() {
  set.seed(6)
  round(50 + rep(c(5, -3, 8, -10), 6) + seq_len(24) / 3 + rnorm(24), 2)
}

test_that("etsfit() refuses a malformed model, level or season", {
  y <- cvets()
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(etsfit(y, per = 4, model = 1), "`model` must be three letters")
  e(etsfit(y, per = 4, level = 1), "`level` must be below 1")
  e(etsfit(y[1:6], per = 4, model = "ANA"), "no model fits")
  # additive errors with a multiplicative season are not a candidate
  e(etsfit(y, per = 4, model = "ANM"), "no model fits")
  e(etsfit(y[1:4], model = "AAN", h = 1, nsim = 10),
    "no candidate model could be fitted to `y`")
})

test_that("each pairing of error and season fits and forecasts", {
  y <- cvets()
  for (m in c("ANA", "MNA", "MNM")) {
    f <- etsfit(y, per = 4, model = m, h = 4, nsim = 20, seed = 1)
    expect_identical(f$e, substr(m, 1L, 1L))
    expect_identical(f$s, substr(m, 3L, 3L))
    expect_true(all(is.finite(f$fit)))
    expect_identical(nrow(f$fc), 4L)
    expect_true(all(f$fc$lo <= f$fc$hi))
  }
})
