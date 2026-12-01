# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# Green, Kolesar and Soares (2001), section 2.1 and figures 1 to 3: lbar 256,
# mu 16, RA 1, PP 1, target 0.2. They print the staff-hours exactly (496
# SIPP Avg, 532 SIPP Max), the 24-hour average to two decimals (0.18), the
# peak as "over 0.44", 16 half-hours above the target and 11 above 110 per
# cent (ours 12: a half-hour mean within 1e-3 of 0.22 sits on the edge).
test_that("erlcyc reproduces the example of section 2.1", {
  e <- erlcyc(lbar = 256, ra = 1, mu = 16, tgt = 0.2,
              rules = c("savg", "smax"))
  expect_equal(e$tab$shrs, c(496, 532), tolerance = testthat_tolerance())
  expect_lte(abs(e$tab$avg[1] - 0.18), 0.005)
  expect_lte(abs(e$tab$wavg[1] - 0.18), 0.005)
  expect_gt(e$tab$pmax[1], 0.44)
  expect_equal(e$tab$nab[1], 16L, tolerance = testthat_tolerance())
  expect_true(e$tab$n110[1] %in% 11:12)
  # figure 3: SIPP Max meets the target at every point of the cycle
  expect_lte(e$tab$pmax[2], 0.2)
  expect_equal(e$tab$n110[2], 0L, tolerance = testthat_tolerance())
  expect_lt(e$tab$ptop[1], 1e-8)
  # the exact supremum in place of the 5-minute points: 536
  x <- erlcyc(lbar = 256, ra = 1, mu = 16, tgt = 0.2, rules = "smax",
              mx = "exact")
  expect_equal(x$tab$shrs, 536, tolerance = testthat_tolerance())
})

# plain R: the rule rates and the Erlang C search from their definitions
.ecs <- function(l, mu, tgt) {
  a <- l / mu
  s <- floor(a) + 1
  repeat {
    b <- 1
    for (k in seq_len(s)) b <- a * b / (k + a * b)
    if (s * b / (s - a * (1 - b)) <= tgt) return(s)
    s <- s + 1
  }
}
test_that("erlcyc rules follow their definitions on a sinusoid", {
  lb <- 30
  ra <- 0.8
  mu <- 2
  tc <- 12
  pl <- 2
  ph <- 1
  e <- erlcyc(lbar = lb, ra = ra, mu = mu, tgt = 0.1, plen = pl, cyc = tc,
              ph = ph, rules = c("savg", "smax", "smix", "lavg"),
              mx = "exact", nrec = 48, nint = 12)
  w <- 2 * pi / tc
  lam <- function(t) lb * (1 + ra * sin(w * (t - ph)))
  t0 <- seq(0, tc - pl, by = pl)
  avg <- vapply(t0, function(a) {
    integrate(lam, a, a + pl, rel.tol = 1e-12)$value / pl
  }, 0)
  mx <- vapply(t0, function(a) {
    -optimize(function(t) -lam(t), c(a, a + pl), tol = 1e-12)$objective
  }, 0)
  up <- vapply(t0, function(a) {
    g <- seq(a, a + pl, length.out = 2001)
    all(diff(lam(g)) > 0)
  }, NA)
  st <- e$stf
  expect_equal(st$leff[st$rule == "savg"], avg, tolerance = 1e-10)
  expect_equal(st$leff[st$rule == "smax"], pmax(mx, lam(t0), lam(t0 + pl)),
               tolerance = 1e-8)
  expect_equal(st$leff[st$rule == "smix"], ifelse(up, avg,
               pmax(mx, lam(t0), lam(t0 + pl))), tolerance = 1e-8)
  L <- atan(w / mu) / w
  lag <- vapply(t0, function(a) {
    integrate(lam, a - L, a + pl - L, rel.tol = 1e-12)$value / pl
  }, 0)
  expect_equal(st$leff[st$rule == "lavg"], lag, tolerance = 1e-10)
  expect_equal(e$lag, L, tolerance = testthat_tolerance())
  expect_equal(st$s[st$rule == "savg"],
               vapply(avg, .ecs, 0, mu = mu, tgt = 0.1),
                   tolerance = testthat_tolerance())
})

# plain R: the forward equations by Runge-Kutta with small fixed steps,
# cycle after cycle from empty; the probability of delay at the points
.ecode <- function(lam, mu, s, tc, nrec, top, h = 1e-3, cyc = 8) {
  k <- 0:top
  f <- function(p, l, c) {
    d <- pmin(k, c) * mu * p
    b <- l * p
    b[top + 1] <- 0
    -b - d + c(0, b[-(top + 1)]) + c(d[-1], 0)
  }
  p <- c(1, rep(0, top))
  ns <- length(s)
  n <- round(tc / h)
  out <- numeric(nrec)
  for (cy in seq_len(cyc)) {
    for (i in 0:(n - 1)) {
      t <- i * h
      c <- s[floor(t / tc * ns + 1e-9) + 1]
      j <- round(t / tc * nrec)
      if (abs(t - j * tc / nrec) < h / 2 && j < nrec) {
        out[j + 1] <- sum(p[k >= c])
      }
      k1 <- f(p, lam(t), c)
      k2 <- f(p + h / 2 * k1, lam(t + h / 2), c)
      k3 <- f(p + h / 2 * k2, lam(t + h / 2), c)
      k4 <- f(p + h * k3, lam(t + h), c)
      p <- p + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    }
  }
  out
}
test_that("erlcyc solves the forward equations (plain R check)", {
  e <- erlcyc(lbar = 3, ra = 0.9, mu = 1.5, tgt = 0.3, plen = 1, cyc = 4,
              rules = "savg", nrec = 8, nint = 4)
  s <- e$stf$s
  top <- ceiling(max(s) + 3 * 1.9 / 1.5 + 10 * sqrt(3 * 1.9 / 1.5 + 1) + 20)
  lam <- function(t) 3 * (1 + 0.9 * sin(2 * pi * t / 4))
  pd <- .ecode(lam, 1.5, s, 4, 8, top)
  # the package's steps (h times the largest rate at most 1) against
  # steps of 1e-3: the probabilities agree to about 1e-6
  expect_lt(max(abs(e$curve$pd - pd)), 1e-5)
  expect_lt(abs(e$tab$avg - mean(pd)), 1e-5)
  hh <- colMeans(matrix(pd, 2))
  expect_lt(abs(e$tab$pimax - max(hh)), 1e-5)
  expect_equal(e$tab$nab, sum(hh > 0.3), tolerance = testthat_tolerance())
  expect_equal(e$tab$n110, sum(hh > 0.33), tolerance = testthat_tolerance())
})

test_that("erlcyc with amplitude 0 is the stationary Erlang C result", {
  e <- erlcyc(lbar = 40, ra = 0, mu = 4, tgt = 0.2,
              rules = c("savg", "smax", "lmix"), plen = 2)
  s <- .ecs(40, 4, 0.2)
  expect_true(all(e$stf$s == s))
  a <- 10
  b <- 1
  for (k in seq_len(s)) b <- a * b / (k + a * b)
  pc <- s * b / (s - a * (1 - b))
  expect_equal(e$curve$pd, rep(pc, nrow(e$curve)), tolerance = 1e-9)
  expect_equal(e$tab$shrs, rep(24 * s, 3), tolerance = testthat_tolerance())
})

test_that("with very fast service lagged and unlagged rules agree", {
  e <- erlcyc(lbar = 2000, ra = 0.5, mu = 500, tgt = 0.2,
              rules = c("savg", "lavg", "smax", "lmax"), nrec = 48)
  st <- split(e$stf$s, e$stf$rule)
  expect_equal(st$savg, st$lavg, tolerance = testthat_tolerance())
  expect_equal(st$smax, st$lmax, tolerance = testthat_tolerance())
  expect_lt(e$lag, 0.0021)
})

test_that("rates constant in periods give erlstf(tv = TRUE)", {
  lam <- c(20, 15, 12, 10, 12, 20, 40, 60, 70, 75, 80, 80)
  e <- erlcyc(lam = lam, mu = 15, tgt = 0.2, cyc = 12, rules = "savg",
              nrec = 120, nint = 12)
  s <- erlstf(lam, mu = 15, tgt = 0.2, by = "pw", tv = TRUE, nstep = 10)
  expect_output(print(s))
  expect_equal(e$stf$s, s$tab$c, tolerance = testthat_tolerance())
  expect_equal(e$curve$pd, s$tv$pd, tolerance = 1e-10)
  expect_equal(e$stf$leff, lam, tolerance = testthat_tolerance())
})

test_that("erlinf: the closed form equals the solved ODE m' = lam - mu m", {
  lb <- 200
  ra <- 0.5
  mu <- 2
  tc <- 48
  i <- erlinf(lbar = lb, ra = ra, mu = mu, cyc = tc, n = 96)
  expect_output(print(i))
  w <- 2 * pi / tc
  lam <- function(t) lb * (1 + ra * sin(w * t))
  # Runge-Kutta over five cycles from m = lbar / mu
  h <- 0.01
  m <- lb / mu
  tt <- seq(0, 5 * tc - h, by = h)
  rec <- numeric(96)
  for (t in tt) {
    j <- round((t - 4 * tc) / (tc / 96))
    if (t >= 4 * tc - h / 2 && abs(t - 4 * tc - j * tc / 96) < h / 2) {
      rec[j + 1] <- m
    }
    f <- function(t, m) lam(t) - mu * m
    k1 <- f(t, m)
    k2 <- f(t + h / 2, m + h / 2 * k1)
    k3 <- f(t + h / 2, m + h / 2 * k2)
    k4 <- f(t + h, m + h * k3)
    m <- m + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
  }
  expect_equal(i$curve$m, rec, tolerance = 1e-8)
  # the 2007 paper's equation 4.5 written out
  g <- w / mu
  t <- i$curve$t
  f45 <- lb / mu + lb * ra / (mu * (1 + g^2)) * (sin(w * t) - g * cos(w * t))
  expect_equal(i$curve$m, f45, tolerance = 1e-12)
  expect_equal(i$lag, atan(w / mu) / w, tolerance = testthat_tolerance())
  expect_equal(i$damp, mu / sqrt(mu^2 + w^2), tolerance = testthat_tolerance())
  expect_equal(i$tpk, tc / 4 + i$lag, tolerance = testthat_tolerance())
  expect_equal(i$curve$lpsa, lam(t - 1 / mu) / mu,
      tolerance = testthat_tolerance())
  # steps: exponential within cells, periodic
  s <- erlinf(lam = c(10, 30, 20, 5), mu = 0.7, cyc = 8, n = 8)
  m0 <- s$curve$m[1]
  a <- c(10, 30, 20, 5) / 0.7
  m <- m0
  for (j in 1:4) m <- a[j] + (m - a[j]) * exp(-0.7 * 2)
  expect_equal(m, m0, tolerance = 1e-12)
  expect_equal(s$curve$m[2], a[1] + (m0 - a[1]) * exp(-0.7), tolerance = 1e-12)
})

# Table 8, sinusoidal half (lbar 948, RA 1, mu 10, PP 1, target 0.2): the
# staff-hours of SIPP Avg and Lag Avg are reproduced exactly; SIPP Max and
# Lag Max within 2 of 2706 and 2707; the Max rules meet the target in every
# half-hour, as printed.
test_that("erlcyc reproduces the staff-hours of Table 8", {
  skip_on_cran()
  e <- erlcyc(lbar = 948, ra = 1, mu = 10, tgt = 0.2,
              rules = c("savg", "lavg", "smax", "lmax"), ph = 6)
  expect_equal(e$tab$shrs[1:2], c(2520, 2519), tolerance = testthat_tolerance())
  expect_lte(max(abs(e$tab$shrs[3:4] - c(2706, 2707))), 2)
  expect_equal(e$tab$n110[3:4], c(0L, 0L), tolerance = testthat_tolerance())
  expect_equal(e$tab$pimax[3:4], c(0.186, 0.186), tolerance = 0.0005 / 0.186)
  expect_true(all(e$tab$n110[1:2] >= 20))
})

test_that("erlisa converges and meets the target at every point", {
  s <- erlisa(lbar = 20, ra = 0.8, mu = 2, tgt = 0.2, pat = 0.5,
              nrec = 96, nint = 48)
  expect_output(print(s))
  expect_true(s$conv)
  expect_true(all(s$curve$pd <= 0.2 + 1e-12))
  expect_equal(s$shrs, sum(s$curve$s) * 24 / 96,
      tolerance = testthat_tolerance())
  expect_equal(s$per$cp, apply(matrix(s$curve$s, 4), 2, max),
      tolerance = testthat_tolerance())
  # stationary input: the ISA staffing is the Erlang A number throughout
  z <- erlisa(lbar = 20, ra = 0, mu = 2, tgt = 0.2, pat = 0.5, nrec = 24,
              nint = 24)
  q <- erlq(20, mu = 2, c = unique(z$curve$s), pat = 0.5)$tab$pw
  expect_length(unique(z$curve$s), 1L)
  expect_lte(q, 0.2 + 1e-9)
})

test_that("erlcyc with patience: Erlang A staffing, abandonment share", {
  e <- erlcyc(lbar = 50, ra = 0.5, mu = 5, tgt = 0.2, pat = 0.2,
              rules = "savg", nrec = 96)
  l <- e$stf$leff
  s <- vapply(l, function(x) {
    c <- 1
    while (erlq(x, mu = 5, c = c, pat = 0.2)$tab$pw > 0.2) c <- c + 1
    c
  }, 0)
  expect_equal(e$stf$s, s, tolerance = testthat_tolerance())
  expect_gt(e$tab$pab, 0)
  expect_lt(e$tab$pab, 0.2)
  # endless patience is the model without abandonment
  a <- erlcyc(lbar = 50, ra = 0.5, mu = 5, tgt = 0.2, pat = 1e9,
              rules = "savg", nrec = 96)
  b <- erlcyc(lbar = 50, ra = 0.5, mu = 5, tgt = 0.2, rules = "savg",
              nrec = 96)
  expect_equal(a$curve$pd, b$curve$pd, tolerance = 1e-6)
})

test_that("SPHA is SIPP Max, MOL uses the infinite-server load", {
  e <- erlcyc(lbar = 60, ra = 0.7, mu = 1, tgt = 0.2, plen = 8,
              rules = c("smax", "spha", "lmax", "lspha", "mavg", "mmax"),
              nrec = 96, nint = 48)
  st <- split(e$stf$leff, e$stf$rule)
  expect_equal(st$spha, st$smax, tolerance = testthat_tolerance())
  expect_equal(st$lspha, st$lmax, tolerance = testthat_tolerance())
  # mu m(t) = lbar (1 + ra d sin(w (t - L))) integrated over each period
  i <- erlinf(lbar = 60, ra = 0.7, mu = 1)
  w <- 2 * pi / 24
  a <- c(0, 8, 16)
  mm <- 60 * (8 - 0.7 * i$damp / w * (cos(w * (a + 8 - i$lag)) -
                                        cos(w * (a - i$lag)))) / 8
  expect_equal(st$mavg, mm, tolerance = 1e-12)
  expect_true(all(st$mmax >= st$mavg))
})

test_that("Table 9 winner and the reliability grid", {
  e <- erlcyc(lbar = 256, ra = 1, mu = 16, tgt = 0.2)
  ok <- e$tab[e$tab$n110 == 0, ]
  pr <- c("savg", "smax", "lavg", "lmax", "smix", "lmix")
  ok <- ok[order(ok$shrs, match(ok$rule, pr)), ]
  code <- c(savg = 4, smax = 5, smix = 6, lavg = 7, lmax = 8, lmix = 9)
  expect_equal(e$win, if (nrow(ok)) unname(code[ok$rule[1]]) else 0,
      tolerance = testthat_tolerance())
  r <- erlrel(mu = c(4, 8), rho = 2, ra = c(0.5, 1), plen = 2, tgt = 0.2,
              rules = c("savg", "smax"))
  expect_output(print(r))
  expect_equal(nrow(r$tab), 8L, tolerance = testthat_tolerance())
  one <- erlcyc(lbar = 16, ra = 1, mu = 8, tgt = 0.2, plen = 2,
                rules = c("savg", "smax"))
  k <- r$tab$ra == 1 & r$tab$mu == 8
  expect_equal(r$tab$n110[k], one$tab$n110, tolerance = testthat_tolerance())
  expect_equal(r$tab$shrs[k], one$tab$shrs, tolerance = testthat_tolerance())
  m <- r$main[r$main$rule == "savg" & r$main$par == "ra", ]
  expect_equal(m$nun, c(sum(r$tab$n110[r$tab$rule == "savg" &
                                         r$tab$ra == 0.5] > 0),
                        sum(r$tab$n110[r$tab$rule == "savg" &
                                         r$tab$ra == 1] > 0)),
                                             tolerance = testthat_tolerance())
  expect_equal(sum(r$two$n[r$two$rule == "savg" & r$two$p1 == "ra" &
                             r$two$p2 == "mu"]), 4,
                                 tolerance = testthat_tolerance())
  expect_true(all(r$win$win == -1))
  expect_output(print(r, what = "n110"), "rho 2 mu 4")
  expect_output(print(r, what = "meas"), "Mu 4")
  expect_equal(summary(r)$main$pct, 100 * r$main$nun / r$main$n,
      tolerance = testthat_tolerance())
})

test_that("erlcyc refuses impossible input in words", {
  expect_error(erlcyc(mu = 1), "give the rate")
  expect_error(erlcyc(lam = c(1, 2), lbar = 2, ra = 0.5, mu = 1), "not both")
  expect_error(erlcyc(lbar = 2, ra = 1.5, mu = 1), "`ra`")
  expect_error(erlcyc(lam = c(1, -2), mu = 1), "from 0")
  expect_error(erlcyc(lbar = 2, ra = 0.5, mu = 1, plen = 5), "divide")
  expect_error(erlcyc(lbar = 2, ra = 0.5, mu = 1, rules = "best"), "rules")
  expect_error(erlcyc(lbar = 2, ra = 0.5, mu = 1, nrec = 100), "nrec")
  expect_error(erlcyc(lbar = 2, ra = 0.5, mu = 1, lag = "x"), "lag")
  expect_error(erlcyc(lbar = 2, ra = 0.5, mu = 1, tgt = 1), "tgt")
  expect_error(erlrel(mu = 1, rho = 2, ra = 2), "`ra`")
  expect_error(erlisa(lbar = 2, ra = 0.5, mu = 1, maxit = 0), "maxit")
})

test_that("print and plot draw the paper's layouts and figures", {
  e <- erlcyc(lbar = 64, ra = 1, mu = 8, tgt = 0.2, plen = 2,
              nrec = 96, nint = 48)
  expect_output(print(e), "Staff-hours")
  expect_output(print(e), "Winning method")
  g <- erlcyc(lam = 30 + 20 * sin(2 * pi * (0:47) / 48), mu = 6,
              tgt = 0.2, rules = "lmax", nrec = 96)
  expect_lt(abs(g$ra - 20 / 30), 0.02)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  d <- plot(e, type = "rate", rule = "smax")
  expect_equal(d$s, e$stf$s[e$stf$rule == "smax"],
      tolerance = testthat_tolerance())
  d <- plot(e, rule = "lmax")
  p <- e$curve$pd[e$curve$rule == "lmax"]
  expect_equal(d$pd, c(p, p[1]), tolerance = testthat_tolerance())
  d <- plot(g, type = "rate")
  expect_equal(nrow(d), 48L, tolerance = testthat_tolerance())
  expect_silent(plot(g))
  expect_error(plot(e, rule = "nope"), "rule")
  i <- plot(erlinf(lbar = 10, ra = 0.5, mu = 1))
  expect_identical(unique(i$series), c("PSA", "lagged PSA", "Exact = MOL"))
  s <- erlisa(lbar = 10, ra = 0.5, mu = 2, tgt = 0.2, nrec = 48)
  expect_named(plot(s), c("staff", "delay"))
})

test_that("linear interpolation of a grid: rule rates and the exact load", {
  g <- c(4, 10, 16, 8, 2, 1)
  e <- erlcyc(lam = g, interp = "linear", mu = 1, tgt = 0.2, plen = 2,
              cyc = 12, rules = c("savg", "smax", "smix"), mx = "exact",
              nrec = 24, nint = 6)
  lam <- function(t) approx(c(0, 2 * 1:6), c(g, g[1]), t %% 12)$y
  st <- split(e$stf$leff, e$stf$rule)
  # trapezoids: the period [2i, 2i + 2] is one linear cell
  expect_equal(st$savg, (g + c(g[-1], g[1])) / 2, tolerance = 1e-12)
  expect_equal(st$smax, pmax(g, c(g[-1], g[1])), tolerance = 1e-12)
  expect_equal(st$smix, ifelse(c(g[-1], g[1]) > g, st$savg, st$smax),
      tolerance = testthat_tolerance())
  # the infinite-server mean against Runge-Kutta in plain R
  i <- erlinf(lam = g, interp = "linear", mu = 0.8, cyc = 12, n = 12)
  h <- 0.005
  m <- mean(g) / 0.8
  rec <- numeric(12)
  for (t in seq(0, 60 - h, by = h)) {
    if (t >= 48 - h / 2 && abs((t - 48) - round(t - 48)) < h / 2) {
      rec[round(t - 48) + 1] <- m
    }
    f <- function(t, m) lam(t) - 0.8 * m
    k1 <- f(t, m)
    k2 <- f(t + h / 2, m + h / 2 * k1)
    k3 <- f(t + h / 2, m + h / 2 * k2)
    k4 <- f(t + h, m + h * k3)
    m <- m + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
  }
  expect_equal(i$curve$m, rec, tolerance = 1e-8)
})
