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
    expect_gte(s$sl[i], 0.9)
  }
})

test_that("probability of waiting, mean wait and abandonment targets", {
  s <- erlstf(80, 15, tgt = 0.2, by = "pw")$tab
  expect_lte(s$pw, 0.2)
  expect_gt(erlq(80, 15, s$c - 1)$tab$pw, 0.2)
  w <- erlstf(80, 15, tgt = 10 / 3600, by = "wq")$tab
  expect_lte(w$wq, 10 / 3600)
  expect_gt(erlq(80, 15, w$c - 1)$tab$wq, 10 / 3600)
  p <- erlstf(80, 15, tgt = 0.05, by = "pab", pat = 1 / 60)$tab
  expect_lte(p$pab, 0.05)
  expect_gt(erlq(80, 15, p$c - 1, pat = 1 / 60)$tab$pab, 0.05)
})

test_that("the Halfin-Whitt beta solves its equation", {
  s <- erlstf(c(100, 400), 1, tgt = 0.2, by = "pw")$tab
  b <- uniroot(function(b) 1 / (1 + b * pnorm(b) / dnorm(b)) - 0.2,
               c(0, 5), tol = 1e-13)$root
  expect_equal(s$csr, ceiling(c(100, 400) + b * sqrt(c(100, 400))),
      tolerance = testthat_tolerance())
  # at large loads the rule and the exact search are close
  expect_lte(abs(s$c[2] - s$csr[2]), 2)
  expect_equal(s$beta, (s$c - c(100, 400)) / sqrt(c(100, 400)),
      tolerance = testthat_tolerance())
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

test_that("lagged rates by their definitions", {
  l <- c(10, 30, 20, 5)
  a <- erlstf(l, mu = 2, tgt = 0.3, by = "pw", lag = "mean", plen = 1)$tab
  # lam(u - 1/2) averaged over each hour: half of the previous hour's rate
  # and half of its own
  expect_equal(a$leff, (l + l[c(4, 1, 2, 3)]) / 2,
      tolerance = testthat_tolerance())
  b <- erlstf(l, mu = 2, tgt = 0.3, by = "pw", lag = "inf", plen = 1)$tab
  # m' = lam - mu m over many cycles by small Euler steps
  m <- 0
  h <- 1e-4
  avg <- numeric(4)
  for (cy in 1:30) {
    for (i in 1:4) {
      s <- 0
      for (k in 1:10000) {
        m <- m + h * (l[i] - 2 * m)
        s <- s + m * h
      }
      if (cy == 30) avg[i] <- s
    }
  }
  expect_equal(b$leff, 2 * avg, tolerance = 1e-3)
  expect_error(erlstf(l, mu = 1:4, lag = "mean"), "one service rate")
  # lagged by half an hour: hour i covers half of hour i - 1 and half of i
  mx <- erlstf(l, mu = 2, tgt = 0.3, by = "pw", lag = "max")$tab$leff
  expect_equal(mx, pmax(l, l[c(4, 1, 2, 3)]), tolerance = testthat_tolerance())
  mi <- erlstf(l, mu = 2, tgt = 0.3, by = "pw", lag = "mix")$tab$leff
  pr <- l[c(4, 1, 2, 3)]
  expect_equal(mi, ifelse(l > pr, (l + pr) / 2, pmax(l, pr)),
      tolerance = testthat_tolerance())
})

test_that("lagged SIPP meets the target where plain SIPP fails", {
  n <- 24
  lam <- 20 + 15 * sin(2 * pi * (seq_len(n) - 1) / n)
  mu <- 0.5 # two-hour calls: the queue lags the arrivals
  s0 <- erlstf(lam, mu, tgt = 0.2, by = "pw")$tab$c
  s1 <- erlstf(lam, mu, tgt = 0.2, by = "pw", lag = "mean")$tab$c
  # time-average P(all busy) in each hour, from the Kolmogorov forward
  # equations of the M_t/M/c_t queue (RK4, states 0..N), third cycle
  pw <- function(cs) {
    nn <- 200
    p <- c(1, rep(0, nn))
    k <- 0:nn
    dt <- 0.01
    out <- numeric(n)
    f <- function(p, l, c) {
      d <- pmin(k, c) * mu
      b <- l * p
      q <- -b - d * p
      q[-1] <- q[-1] + b[-(nn + 1)]
      q[-(nn + 1)] <- q[-(nn + 1)] + (d * p)[-1]
      q[nn + 1] <- q[nn + 1] + b[nn + 1]
      q
    }
    for (cy in 1:3) {
      for (i in seq_len(n)) {
        acc <- 0
        for (st in 1:100) {
          k1 <- f(p, lam[i], cs[i])
          k2 <- f(p + dt / 2 * k1, lam[i], cs[i])
          k3 <- f(p + dt / 2 * k2, lam[i], cs[i])
          k4 <- f(p + dt * k3, lam[i], cs[i])
          p <- p + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
          acc <- acc + sum(p[k >= cs[i]]) * dt
        }
        if (cy == 3) out[i] <- acc
      }
    }
    out
  }
  w0 <- pw(s0)
  w1 <- pw(s1)
  expect_gt(sum(w0 > 0.25), sum(w1 > 0.25))
  expect_lt(max(w1), max(w0))
})

test_that("tv: the time-varying delay by its Kolmogorov equations", {
  lam <- c(10, 30, 20, 5)
  s <- erlstf(lam, mu = 2, tgt = 0.3, by = "pw", tv = TRUE, nstep = 40)
  cs <- s$tab$c
  # an independent Euler solution with a much finer step, periodic regime
  k <- 0:80
  p <- c(1, rep(0, 80))
  dt <- 0.0005
  mx <- numeric(4)
  for (cy in 1:15) {
    for (i in 1:4) {
      m <- 0
      for (st in seq_len(1 / dt)) {
        d <- pmin(k, cs[i]) * 2 * p
        b <- lam[i] * p
        b[81] <- 0
        q <- -b - d
        q[-1] <- q[-1] + b[-81]
        q[-81] <- q[-81] + d[-1]
        p <- p + dt * q
        m <- max(m, sum(p[k >= cs[i]]))
      }
      if (cy == 15) mx[i] <- m
    }
  }
  expect_equal(s$tab$pdmax, mx, tolerance = 2e-3)
  expect_equal(nrow(s$tv), 160L, tolerance = testthat_tolerance())
  expect_error(erlstf(lam, mu = 1:4, tv = TRUE), "one service rate")
  expect_error(erlstf(lam, mu = 2, tv = NA), "`tv` must be TRUE or FALSE")
})

test_that("erlcmp tabulates the rules as the paper does", {
  lam <- 20 + 15 * sin(2 * pi * (0:11) / 12)
  r <- erlcmp(lam, mu = 0.5, tgt = 0.2, rules = c("none", "inf"),
              nstep = 10)
  expect_output(print(r))
  for (u in c("none", "inf")) {
    s <- erlstf(lam, 0.5, tgt = 0.2, by = "pw", lag = u, tv = TRUE,
                nstep = 10)
    w <- r$tab$rule == u
    expect_equal(r$tab$shrs[w], sum(s$tab$c), tolerance = testthat_tolerance())
    expect_equal(r$tab$nover[w], sum(s$tab$pdmax > 0.22),
        tolerance = testthat_tolerance())
    expect_equal(r$tab$pdmax[w], max(s$tv$pd), tolerance = testthat_tolerance())
    expect_equal(r$curve$pd[r$curve$rule == u], s$tv$pd,
        tolerance = testthat_tolerance())
  }
  expect_error(erlcmp(lam, 0.5, rules = "x"), "`rules` must be among")
  expect_error(erlcmp(lam, 0.5, tgt = 2), "erlcmp: `tgt` must be a share")
})
