# Erlang B, C and A against their definitions.

test_that("Erlang B and C equal the direct series", {
  a <- 4.5
  for (c in 5:9) {
    s <- sum(a^(0:c) / factorial(0:c))
    b <- (a^c / factorial(c)) / s
    # Erlang C from its own definition: the M/M/c waiting probability
    p0 <- 1 / (sum(a^(0:(c - 1)) / factorial(0:(c - 1))) +
                 a^c / factorial(c) * c / (c - a))
    cw <- a^c / factorial(c) * c / (c - a) * p0
    r <- erlq(a * 2, mu = 2, c = c, t = 0.3)$tab
    expect_equal(r$pb, b, tolerance = 1e-12)
    expect_equal(r$pw, cw, tolerance = 1e-12)
    expect_equal(r$wq, cw / (c * 2 - a * 2), tolerance = 1e-12)
    expect_equal(r$lq, a * 2 * cw / (c * 2 - a * 2), tolerance = 1e-12)
    expect_equal(r$sl, 1 - cw * exp(-(c * 2 - a * 2) * 0.3),
                 tolerance = 1e-12)
  }
})

test_that("10 Erlangs on 12 servers: B by the series, C from B", {
  s <- sum(10^(0:12) / factorial(0:12))
  r <- erlq(10, 1, 12)$tab
  expect_equal(r$pb, 10^12 / factorial(12) / s, tolerance = 1e-13)
  expect_equal(r$pw, 12 * r$pb / (12 - 10 * (1 - r$pb)), tolerance = 1e-14)
})

test_that("the queueing package agrees on M/M/c", {
  skip_if_not_installed("queueing")
  m <- queueing::QueueingModel(queueing::NewInput.MMC(lambda = 7, mu = 1.5,
                                                      c = 6))
  r <- erlq(7, 1.5, 6, t = 0.5)$tab
  expect_equal(r$wq, queueing::Wq(m), tolerance = 1e-10)
  expect_equal(r$lq, queueing::Lq(m), tolerance = 1e-10)
  expect_equal(r$sl, m$FWq(0.5), tolerance = 1e-10)
})

test_that("large numbers of servers stay finite", {
  r <- erlq(9500, 1, 10000, t = 0.01)$tab
  expect_true(all(is.finite(unlist(r[, -1]))))
  expect_true(r$pw > 0 && r$pw < 1e-3)
  # the probability of waiting falls as servers are added
  p <- erlq(50, 1, 51:70)$tab$pw
  expect_true(all(diff(p) < 0))
})

test_that("Erlang A with theta = mu is the infinite-server queue", {
  a <- 6
  r <- erlq(a * 3, mu = 3, c = 5, pat = 1 / 3)$tab
  k <- 0:200
  p <- dpois(k, a)
  lq <- sum(pmax(k - 5, 0) * p)
  expect_equal(r$pw, ppois(4, a, lower.tail = FALSE), tolerance = 1e-12)
  expect_equal(r$lq, lq, tolerance = 1e-12)
  expect_equal(r$pab, 3 * lq / (a * 3), tolerance = 1e-12)
  expect_equal(r$wq, lq / (a * 3), tolerance = 1e-12)
})

test_that("Erlang A service level by integration of its definition", {
  lam <- 8
  mu <- 2
  c <- 4
  th <- 6
  t <- 0.4
  r <- erlq(lam, mu, c, t = t, pat = 1 / th)$tab
  # pi by the product formula, truncated far out
  d <- function(k) pmin(k, c) * mu + pmax(k - c, 0) * th
  k <- 0:150
  p <- c(1, cumprod(lam / d(k[-1])))
  p <- p / sum(p)
  # P(T <= t, T < tau) by numerical integration of the hypoexponential
  # density times the survival of the caller's own patience
  hyp <- function(s, rt) {
    vapply(s, function(x) {
      sum(vapply(seq_along(rt), function(i) {
        rt[i] * exp(-rt[i] * x) * prod(rt[-i] / (rt[-i] - rt[i]))
      }, 0))
    }, 0)
  }
  sv <- vapply(0:14, function(j) {
    rt <- c * mu + (0:j) * th
    stats::integrate(function(s) hyp(s, rt) * exp(-th * s), 0, t,
                     rel.tol = 1e-12)$value
  }, 0)
  sl <- sum(p[k < c]) + sum(p[c + 1:15] * sv)
  # the states past c + 14 hold less than 1e-9 of the mass here
  expect_lt(sum(p[k > c + 14]), 1e-9)
  expect_equal(r$sl, sl, tolerance = 1e-8)
  # a tiny abandonment rate gives Erlang C
  rc <- erlq(lam, mu, c + 1, t = t)$tab
  ra <- erlq(lam, mu, c + 1, t = t, pat = 1e9)$tab
  expect_equal(ra$pw, rc$pw, tolerance = 1e-6)
  expect_equal(ra$sl, rc$sl, tolerance = 1e-6)
})

test_that("Erlang A runs above full load", {
  r <- erlq(30, 1, 20, t = 0.1, pat = 0.5)$tab
  expect_true(r$pab > 0.3 && r$pab < 1)
  expect_true(r$sl > 0 && r$sl < 1)
})

test_that("periods are vectorised and named", {
  r <- erlq(c(a = 5, b = 0, c = 9), 1, c(7, 7, 12), t = 0.2)$tab
  expect_identical(r$per, c("a", "b", "c"))
  expect_identical(r$sl[2], 1)
  expect_equal(r$pw[3], erlq(9, 1, 12, t = 0.2)$tab$pw)
})

test_that("refusals in words", {
  expect_error(erlq(10, 1, 10), "period 1 the load")
  expect_error(erlq(c(1, 12), 1, 10), "period 2")
  expect_error(erlq(-1, 1, 2), "`lam` must be at least 0")
  expect_error(erlq(1, 0, 2), "`mu` must be positive")
  expect_error(erlq(1, 1, 2.5), "`c` must be a whole number")
  expect_error(erlq(1:3, 1, 1:2), "recycle")
  expect_error(erlq(1, 1, 2, t = c(1, 2)), "`t` must be a single number")
  expect_error(erlq(1, 1, 2, pat = 0), "`pat` must be positive")
})

test_that("PAM's probability of saturation (D.3.2, D.3.3) is Erlang C", {
  nb <- 6.3
  nt <- 9
  p0 <- 1 / (sum(nb^(0:(nt - 1)) / factorial(0:(nt - 1))) +
               nb^nt / (factorial(nt) * (1 - nb / nt)))
  psat <- nb^nt / (factorial(nt) * (1 - nb / nt)) * p0
  expect_equal(erlq(nb, 1, nt)$tab$pw, psat, tolerance = 1e-13)
})
