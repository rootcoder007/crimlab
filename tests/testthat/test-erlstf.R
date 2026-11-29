# Period-by-period staffing against a direct search on the definitions.

test_that("the least number meeting the target, by a separate search", {
  lam <- c(20, 40, 80, 3)
  mu <- 15
  t <- 15 / 3600
  s <- erlstf(lam, mu, tgt = 0.9, t = t)$tab
  # Erlang C from the direct series, searched from 1
  ec <- function(a, c) {
    p0 <- 1 / (sum(a^(0:(c - 1)) / factorial(0:(c - 1))) +
                 a^c / factorial(c) * c / (c - a))
    a^c / factorial(c) * c / (c - a) * p0
  }
  for (i in seq_along(lam)) {
    a <- lam[i] / mu
    c <- 1
    while (c <= a || 1 - ec(a, c) * exp(-(c * mu - lam[i]) * t) < 0.9) {
      c <- c + 1
    }
    expect_identical(s$c[i], c)
    expect_true(s$sl[i] >= 0.9)
  }
})

test_that("probability of waiting, mean wait and abandonment targets", {
  s <- erlstf(80, 15, tgt = 0.2, by = "pw")$tab
  expect_true(s$pw <= 0.2)
  expect_true(erlq(80, 15, s$c - 1)$tab$pw > 0.2)
  w <- erlstf(80, 15, tgt = 10 / 3600, by = "wq")$tab
  expect_true(w$wq <= 10 / 3600)
  expect_true(erlq(80, 15, w$c - 1)$tab$wq > 10 / 3600)
  p <- erlstf(80, 15, tgt = 0.05, by = "pab", pat = 1 / 60)$tab
  expect_true(p$pab <= 0.05)
  expect_true(erlq(80, 15, p$c - 1, pat = 1 / 60)$tab$pab > 0.05)
})

test_that("the Halfin-Whitt beta solves its equation", {
  s <- erlstf(c(100, 400), 1, tgt = 0.2, by = "pw")$tab
  b <- uniroot(function(b) 1 / (1 + b * pnorm(b) / dnorm(b)) - 0.2,
               c(0, 5), tol = 1e-13)$root
  expect_equal(s$csr, ceiling(c(100, 400) + b * sqrt(c(100, 400))))
  # at large loads the rule and the exact search are close
  expect_lte(abs(s$c[2] - s$csr[2]), 2)
  expect_equal(s$beta, (s$c - c(100, 400)) / sqrt(c(100, 400)))
})

test_that("an idle period needs the least number", {
  s <- erlstf(c(0, 5), 1, tgt = 0.8, t = 0.1)$tab
  expect_identical(s$c[1], 1)
  expect_true(is.na(s$beta[1]))
})

test_that("refusals in words", {
  expect_error(erlstf(10, 1, by = "x"), "`by` must be one of")
  expect_error(erlstf(10, 1, tgt = 1), "`tgt` must be a share")
  expect_error(erlstf(10, 1, tgt = 0, by = "wq"), "`tgt` must be positive")
  expect_error(erlstf(10, 1, by = "pab"), "needs `pat`")
  expect_error(erlstf(10, 1, tgt = 0.99, cmax = 11), "period 1")
})
