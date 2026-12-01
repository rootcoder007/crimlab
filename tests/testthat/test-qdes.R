# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
# qdes(), qdesv(), erlcyc(eval = "sim"), erlisa(eval = "sim"): checks
# against exact values computed here from their definitions. Intervals
# at level 0.99; CRIMLAB_SLOW=true runs the same checks 10 times longer.

slow <- identical(Sys.getenv("CRIMLAB_SLOW"), "true")
nr <- function(n) if (slow) 10L * n else n
# half-width of an interval
hw <- function(lo, hi) (hi - lo) / 2
# a stationary run: one period of length 200, 20 record points
st <- function(...) {
  qdes(ra = 0, cyc = 200, plen = 200, nrec = 20, ncyc = 3, nwarm = 1,
       level = 0.99, ...)
}
# Erlang C from its definition (Shortle et al. 2018, section 3.3)
erlc <- function(a, s) {
  k <- 0:(s - 1)
  top <- a^s / factorial(s) * s / (s - a)
  top / (sum(a^k / factorial(k)) + top)
}

test_that("M/M/s: delay probability and mean wait are Erlang C", {
  q <- st(lbar = 1.5, mu = 1, s = 2, nrep = nr(20), seed = 1)
  c0 <- erlc(1.5, 2)
  expect_equal(c0, 9 / 14, tolerance = 1e-12)
  t <- q$tot
  expect_lte(abs(t$pd - c0), hw(t$pdlo, t$pdhi))
  expect_lte(abs(t$wq - c0 / (2 - 1.5)), hw(t$wqlo, t$wqhi))
  expect_true(q$markov)
  expect_equal(t$pab, 0, tolerance = testthat_tolerance())
  expect_equal(t$pbl, 0, tolerance = testthat_tolerance())
})

test_that("M/M/s+M: delay and abandonment are the birth-death law", {
  lam <- 4
  mu <- 1
  s <- 3
  th <- 0.5
  n <- 0:300
  r <- c(1, cumprod(lam / (pmin(n[-1], s) * mu + pmax(n[-1] - s, 0) * th)))
  p <- r / sum(r)
  pd <- sum(p[n >= s])
  pab <- th * sum(pmax(n - s, 0) * p) / lam
  q <- st(lbar = lam, mu = mu, s = s, pat = 1 / th, nrep = nr(20), seed = 2)
  t <- q$tot
  expect_lte(abs(t$pd - pd), hw(t$pdlo, t$pdhi))
  expect_lte(abs(t$pab - pab), hw(t$pablo, t$pabhi))
})

test_that("M/M/1/K: the blocked fraction is the truncated law", {
  rho <- 0.9
  K <- 3 # one in service, two waiting places
  pk <- (1 - rho) * rho^K / (1 - rho^(K + 1))
  q <- st(lbar = rho, mu = 1, s = 1, room = 2, nrep = nr(20), seed = 3)
  t <- q$tot
  expect_lte(abs(t$pbl - pk), hw(t$pbllo, t$pblhi))
  expect_false(q$markov)
  expect_null(q$curve$px)
})

test_that("M_t/M/s_t: simulation agrees with the exact evaluation", {
  e <- erlcyc(lbar = 20, ra = 0.8, mu = 2, tgt = 0.2, rules = "savg",
              nrec = 96, nint = 48, eval = "sim", rel = "pre",
              nrep = nr(40), level = 0.99, seed = 4)
  sc <- e$simcurve
  # the exact column of the simulation is the Markov curve of erlcyc
  expect_equal(sc$px, e$curve$pd, tolerance = 1e-10)
  # pointwise 99% intervals: few misses
  miss <- mean(sc$px < sc$pdlo | sc$px > sc$pdhi)
  expect_lte(miss, 0.1)
  # the same staffing through qdes: cycle mean of P(N >= s)
  q <- qdes(lbar = 20, ra = 0.8, mu = 2, s = e$stf$s, nrec = 96,
            rel = "pre", nrep = nr(40), level = 0.99, seed = 4)
  expect_lte(abs(q$pdavg[1] - mean(e$curve$pd)), hw(q$pdavg[2], q$pdavg[3]))
  expect_equal(q$curve$pd, sc$pd, tolerance = testthat_tolerance())
})

test_that("ISA: simulated and exact algorithms agree (exponential)", {
  # 200 replications: with fewer the estimation noise of the 0.2 tail
  # moves the staffing by more than one server between iterations
  a <- list(lbar = 20, ra = 0.8, mu = 2, tgt = 0.2, pat = 1, nrec = 96,
            nint = 48)
  x <- do.call(erlisa, a)
  s <- do.call(erlisa, c(a, list(eval = "sim", rel = "pre",
                                 nrep = nr(200), level = 0.99, seed = 5)))
  expect_true(x$conv)
  expect_true(s$conv)
  # the simulation estimate covers the exact value of its own staffing
  expect_lte(abs(s$avg - s$avgx), hw(s$avglo, s$avghi))
  # the staffing functions: within one server nearly everywhere
  d <- abs(s$curve$s - x$curve$s)
  expect_lte(max(d), 2)
  expect_gte(mean(d <= 1), 0.9)
  expect_lte(abs(s$shrs - x$shrs) / x$shrs, 0.03)
  # the exact staffing evaluated by simulation meets its exact delay mean
  q <- qdes(lbar = 20, ra = 0.8, mu = 2, pat = 1, s = x$curve$s,
            nrec = 96, rel = "pre", nrep = nr(40), level = 0.99, seed = 6)
  expect_lte(abs(q$pdavg[1] - mean(x$curve$pd)), hw(q$pdavg[2], q$pdavg[3]))
})

test_that("ISA with lognormal service runs and meets the target", {
  s <- erlisa(lbar = 20, ra = 0.8, mu = 2, tgt = 0.2, pat = 1, nrec = 48,
              nint = 24, eval = "sim", svc = list(d = "lnorm", cv2 = 3),
              nrep = nr(200), seed = 7)
  expect_true(s$conv)
  expect_true(is.na(s$avgx))
  expect_lte(s$pmax, 0.35)
  expect_identical(s$simcfg$svc$d, "lnorm")
  expect_equal(s$simcfg$svc$cv2, 3, tolerance = testthat_tolerance())
})

test_that("M/G/1: mean waits are Pollaczek-Khinchine (det, exp, gamma)", {
  lam <- 0.8
  mu <- 1
  c2 <- c(0, 1, 4)
  pk <- lam * (1 + c2) / (2 * mu^2 * (1 - lam / mu))
  expect_equal(pk, c(2, 4, 10), tolerance = testthat_tolerance())
  v <- qdesv(lbar = lam, ra = 0, mu = mu, s = 1, cv2 = c2, cyc = 500,
             plen = 500, nrec = 50, nrep = nr(20), level = 0.99, seed = 8)
  t <- v$tab
  expect_equal(t$pk, pk, tolerance = 1e-12)
  expect_true(all(abs(t$wq - pk) <= hw(t$wqlo, t$wqhi)))
  # the delay probability of M/G/1 is rho whatever the law
  expect_true(all(abs(t$pd - lam) <= hw(t$pdlo, t$pdhi)))
})

test_that("M/G/infinity: mean number in system is lam E S for any law", {
  for (sv in list(NULL, "det", list(d = "lnorm", cv2 = 2),
                  list(d = "h2", cv2 = 4))) {
    q <- st(lbar = 5, mu = 1, s = 1e4, svc = sv, nrep = nr(20), seed = 9)
    t <- q$tot
    expect_lte(abs(t$en - 5), hw(t$enlo, t$enhi))
    expect_equal(t$pd, 0, tolerance = testthat_tolerance())
  }
})

test_that("each law has the asked mean and cv2", {
  m <- 2
  laws <- list(list(d = "exp"), list(d = "erlang", cv2 = 0.25),
               list(d = "h2", cv2 = 3), list(d = "lnorm", cv2 = 0.5),
               list(d = "gamma", cv2 = 2), list(d = "weibull", cv2 = 0.7),
               list(d = "det"), c(1, 2, 2, 7))
  want <- c(1, 0.25, 3, 0.5, 2, 0.7, 0, NA)
  for (i in seq_along(laws)) {
    q <- qdes(lbar = 50, ra = 0, mu = 1 / m, s = 1e5, svc = laws[[i]],
              cyc = 100, plen = 100, nrec = 10, nrep = 2, ncyc = 1,
              nwarm = 0, trace = TRUE, seed = 10 + i)
    x <- q$trace$svc
    w <- if (is.na(want[i])) var(c(1, 2, 2, 7)) * 3 / 4 / 9 else want[i]
    mm <- if (is.na(want[i])) 3 else m
    expect_equal(q$svc$m, mm, tolerance = 1e-12)
    expect_equal(q$svc$cv2, w, tolerance = 1e-9)
    expect_lte(abs(mean(x) - mm), 5 * sqrt(w * mm^2 / length(x)) + 1e-12)
    expect_lte(abs(var(x) / mean(x)^2 - w), 0.25 * w + 0.02)
  }
  q <- qdes(lbar = 50, ra = 0, mu = 1, s = 1e5, svc = c(1, 2, 2, 7),
            cyc = 10, plen = 10, nrec = 10, nrep = 2, ncyc = 1, nwarm = 0,
            trace = TRUE)
  expect_true(all(q$trace$svc %in% c(1, 2, 7)))
})

test_that("deterministic service: every call as computed by hand", {
  q <- qdes(lbar = 1.5, ra = 0, mu = 1, s = 2, svc = "det", cyc = 20,
            plen = 20, nrec = 10, nrep = 2, ncyc = 1, nwarm = 0,
            trace = TRUE, seed = 11)
  tr <- q$trace
  done <- tr$out == 2
  expect_true(all(tr$svc == 1))
  expect_equal(tr$end[done], tr$st[done] + 1, tolerance = 1e-12)
  # first come first served on two servers, call by call: a call starts
  # at the later of its arrival and the second-earliest end before it
  fr <- c(0, 0)
  for (i in seq_len(nrow(tr))) {
    u <- max(tr$a[i], min(fr))
    if (u + 1 <= 20) {
      expect_equal(tr$st[i], u, tolerance = 1e-12)
      fr[which.min(fr)] <- u + 1
    }
  }
  # and the same waits as the log bookkeeping of qsamp()
  b <- qsamp(tr$a[done], tr$svc[done], c = 2)
  expect_output(print(b))
  expect_equal(b$tab$wq, tr$st[done] - tr$a[done], tolerance = 1e-12)
})

test_that("same seed, same result; another seed, another", {
  a <- list(lbar = 10, ra = 0.5, mu = 2, s = c(rep(8, 12), rep(5, 12)),
            svc = list(d = "gamma", cv2 = 0.5), pat = 1,
            patd = list(d = "weibull", cv2 = 1.5), nrep = 3, nrec = 48)
  q1 <- do.call(qdes, c(a, seed = 12))
  q2 <- do.call(qdes, c(a, seed = 12))
  q3 <- do.call(qdes, c(a, seed = 13))
  expect_identical(q1$tot, q2$tot)
  expect_identical(q1$curve, q2$curve)
  expect_false(identical(q1$tot, q3$tot))
  # the measures are probabilities and sensible
  expect_true(all(q1$per$pd >= 0 & q1$per$pd <= 1, na.rm = TRUE))
  expect_gt(q1$tot$pab, 0)
  expect_false(q1$markov)
})

test_that("both removal rules run; exhaustive never releases a call", {
  a <- list(lbar = 10, ra = 0.9, mu = 1, s = c(rep(16, 12), rep(2, 12)),
            nrep = 2, nrec = 48, ncyc = 2, trace = TRUE, seed = 14)
  qe <- do.call(qdes, c(a, rel = "exh"))
  qp <- do.call(qdes, c(a, rel = "pre"))
  te <- qe$trace
  ok <- te$out == 2
  expect_equal(te$end[ok] - te$st[ok], te$svc[ok], tolerance = 1e-9)
  tp <- qp$trace
  okp <- tp$out == 2
  # pre-emption lengthens some sojourns in service beyond their need
  expect_true(any(tp$end[okp] - tp$st[okp] > tp$svc[okp] + 1e-9))
  expect_identical(qp$rel, "pre")
})

test_that("refusals name the argument", {
  b <- list(lbar = 1, ra = 0, mu = 1, s = 1, cyc = 10, plen = 10,
            nrec = 10, nrep = 2)
  f <- function(...) do.call(qdes, utils::modifyList(b, list(...)))
  expect_error(f(svc = list(d = "erlang", cv2 = 0.3)), "1 / k")
  expect_error(f(svc = list(d = "h2", cv2 = 0.5)), "from 1")
  expect_error(f(svc = list(d = "gamma")), "needs `cv2`")
  expect_error(f(svc = "beta"), "not one of")
  expect_error(f(svc = c(1, -1)), "durations from 0")
  expect_error(f(nwarm = 3, ncyc = 3), "less than `ncyc`")
  expect_error(f(nrep = 1), "nrep")
  expect_error(f(s = c(1, 2, 3)), "dividing `nrec`")
  expect_error(f(s = 1.5), "whole numbers")
  expect_error(f(rel = "both"), "rel")
  expect_error(f(lbar = NULL), "rate")
})

test_that("exact calls are unchanged; prints and plots work", {
  e <- erlcyc(lbar = 20, ra = 0.8, mu = 2, rules = "savg", nrec = 96,
              nint = 48)
  expect_null(e$sim)
  i <- erlisa(lbar = 20, ra = 0.8, mu = 2, pat = 1, nrec = 96, nint = 48)
  expect_null(i$avglo)
  q <- qdes(lbar = 20, ra = 0.6, mu = 2, s = c(rep(17, 12), rep(10, 12)),
            nrep = 3, nrec = 96, rel = "pre")
  expect_output(print(q), "P\\(delay\\)")
  v <- qdesv(lbar = 0.8, ra = 0, mu = 1, s = 1, cyc = 100, plen = 100,
             nrec = 10, nrep = 3, cv2 = c(0, 1))
  expect_output(print(v), "cv2")
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  on.exit({
    grDevices::dev.off()
    unlink(f)
  })
  expect_silent(plot(q, tgt = 0.2))
  expect_silent(plot(v))
  expect_silent(plot(v, what = "pd"))
})
