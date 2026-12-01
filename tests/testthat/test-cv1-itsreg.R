# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# itsreg(): the print of each method, the checks of a control series, a
# lag with no autocovariance, and the limits of Prais-Winsten

cvits <- function() {
  set.seed(4)
  round(20 + seq_len(24) / 2 + 4 * (seq_len(24) > 12) + rnorm(24), 2)
}

test_that("print names each method and its kind of effect", {
  y <- cvits()
  o <- itsreg(y, at = 12, lag = 1)
  out <- capture.output(v <- print(o))
  expect_identical(v, o)
  expect_match(out[1L], "^itsreg: 24 periods, least squares, Newey-West")
  expect_match(out[1L], "\\(lag 1\\); interruption after 12$")
  expect_true(any(grepl("^change against the earlier trend", out)))
  p <- itsreg(y, at = 12, mthd = "pw")
  expect_output(print(p), "Prais-Winsten \\(rho ")
  q <- itsreg(round(y), at = 12, mthd = "poisson", lag = 1)
  expect_output(print(q), "Poisson, Newey-West.*rate ratio against")
  r <- itsreg(round(y), at = 12, mthd = "quasi")
  expect_output(print(r), "quasi-Poisson; interruption")
})

test_that("a control series has one value per period and its exposure", {
  y <- round(cvits())
  ct <- round(y * 0.8)
  expect_error(itsreg(y, at = 12, ctl = ct[-1L]),
               "`ctl` must have one value per period, 24", fixed = TRUE)
  a <- itsreg(y, at = 12, ctl = ct, mthd = "poisson", lag = 1)
  b <- itsreg(y, at = 12, ctl = ct, cexpo = rep(1, 24), mthd = "poisson",
              lag = 1)
  expect_equal(a$coef$est, b$coef$est, tolerance = 1e-12)
  c2 <- itsreg(y, at = 12, ctl = ct, cexpo = rep(2, 24), mthd = "poisson",
               lag = 1)
  expect_false(isTRUE(all.equal(a$coef$est, c2$coef$est)))
})

test_that("a series with no autocovariance gets lag 0", {
  expect_identical(.itlag(rep(0, 10)), 0)
})

test_that("Prais-Winsten refuses an autocorrelation that reaches 1", {
  expect_error(itsreg(2^(1:30), at = 15, mthd = "pw"),
               "the autocorrelation of the residuals reached 1", fixed = TRUE)
  # residuals of exactly 0: no autocorrelation to estimate, rho stays 0
  p <- itsreg(rep(0, 24), at = 12, mthd = "pw")
  expect_identical(p$rho, 0)
})
