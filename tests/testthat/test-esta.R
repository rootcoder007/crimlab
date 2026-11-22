# smlci() and mnarsn() (R/esta.R). The interval references come from
# stats 4.6.1 (binom.test(), poisson.test(), and uniroot() at tol 1e-14
# for the mid-p ends), printed with sprintf("%.15g"); the other values
# are the published formulas written out.

test_that("smlci() gives the exact intervals of stats", {
  cp <- smlci(2, 40, method = "cp")
  expect_named(cp, c("x", "est", "lo", "hi"))
  expect_equal(cp[["est"]], 0.05)
  # binom.test(2, 40)$conf.int
  expect_equal(c(cp[["lo"]], cp[["hi"]]),
               c(0.00611364659935084, 0.169196863959418), tolerance = 1e-12)
  g <- smlci(4)
  # poisson.test(4)$conf.int
  expect_equal(c(g[["lo"]], g[["hi"]]),
               c(1.08986537362633, 10.2415886754037), tolerance = 1e-12)
  expect_identical(g[["est"]], 4)
  expect_identical(smlci(0)[["lo"]], 0)
  expect_equal(smlci(0)[["hi"]], stats::qgamma(0.975, 1), tolerance = 1e-15)
})

test_that("smlci() gives Wilson, Agresti-Coull and Jeffreys by formula", {
  z <- stats::qnorm(0.975)
  w <- smlci(5, 20)
  p <- 0.25
  half <- z * sqrt(p * (1 - p) / 20 + z^2 / 1600)
  expect_equal(c(w[["lo"]], w[["hi"]]),
               (p + z^2 / 40 + c(-1, 1) * half) / (1 + z^2 / 20),
               tolerance = 1e-12)
  # the same code as svypci() at the sample size
  s <- svypci(0.25, 0.01, 20, method = "wilson")
  expect_equal(c(w[["lo"]], w[["hi"]]), c(s[["lo"]], s[["hi"]]))
  a <- smlci(5, 20, method = "ac")
  nt <- 20 + z^2
  pt <- (5 + z^2 / 2) / nt
  expect_equal(c(a[["lo"]], a[["hi"]]),
               pt + c(-1, 1) * z * sqrt(pt * (1 - pt) / nt),
               tolerance = 1e-12)
  # kept within 0 and 1
  expect_identical(smlci(0, 20, method = "ac")[["lo"]], 0)
  expect_identical(smlci(20, 20, method = "ac")[["hi"]], 1)
  j <- smlci(c(0, 5, 20), 20, method = "jeffreys")
  expect_equal(j[["lo"]], c(0, stats::qbeta(0.025, 5.5, 15.5),
                            stats::qbeta(0.025, 20.5, 0.5)))
  expect_equal(j[["hi"]], c(stats::qbeta(0.975, 0.5, 20.5),
                            stats::qbeta(0.975, 5.5, 15.5), 1))
})

test_that("smlci() finds the mid-p ends", {
  m <- smlci(c(5, 0, 20), 20, method = "midp")
  # uniroot() on 0.5 dbinom + the tail, tol 1e-14
  expect_equal(m[["lo"]][[1L]], 0.0978600849409489, tolerance = 1e-12)
  expect_equal(m[["hi"]][[1L]], 0.470223799542421, tolerance = 1e-12)
  expect_identical(m[["lo"]][[2L]], 0)
  expect_identical(m[["hi"]][[3L]], 1)
  # at the ends the half chance is alpha / 2
  expect_equal(
    0.5 * stats::dbinom(5, 20, m[["lo"]][[1L]]) +
      stats::pbinom(5, 20, m[["lo"]][[1L]], lower.tail = FALSE),
    0.025, tolerance = 1e-12
  )
  # narrower than Clopper-Pearson
  cp <- smlci(5, 20, method = "cp")
  expect_gt(m[["lo"]][[1L]], cp[["lo"]])
  expect_lt(m[["hi"]][[1L]], cp[["hi"]])
})

test_that("smlci() gives Byar's limits and rates per exposure", {
  z <- stats::qnorm(0.975)
  b <- smlci(c(0, 4), method = "byar")
  expect_identical(b[["lo"]][[1L]], 0)
  expect_equal(b[["lo"]][[2L]], 4 * (1 - 1 / 36 - z / 6)^3,
               tolerance = 1e-12)
  expect_equal(b[["hi"]], c((1 - 1 / 9 + z / 3)^3,
                            5 * (1 - 1 / 45 + z / (3 * sqrt(5)))^3),
               tolerance = 1e-12)
  # close to the exact interval
  expect_equal(b[["hi"]][[2L]], smlci(4)[["hi"]], tolerance = 1e-3)
  r <- smlci(4, expo = 18250, per = 1e5)
  expect_equal(r[["est"]], 4 / 18250 * 1e5)
  expect_equal(r[["lo"]], 1.08986537362633 * 1e5 / 18250, tolerance = 1e-12)
  pc <- smlci(c(0, 3), 25, per = 100)
  expect_equal(pc[["est"]], c(0, 12))
  expect_lt(abs(pc[["lo"]][[1L]]), 1e-12)
})

test_that("smlci() recycles, passes NA and checks the level", {
  v <- smlci(c(1, NA, 3), 10, method = "cp")
  expect_true(all(is.na(v[2L, c("est", "lo", "hi")])))
  expect_identical(v[["x"]], c(1, NA, 3))
  expect_equal(v[3L, "lo"], smlci(3, 10, method = "cp")[["lo"]])
  expect_true(all(is.na(smlci(NA_real_, 5, method = "midp")[c("lo", "hi")])))
  w90 <- smlci(3, 10, level = 0.9)
  w95 <- smlci(3, 10)
  expect_gt(w90[["lo"]], w95[["lo"]])
  expect_true(is.na(smlci(2, expo = NA_real_)[["est"]]))
})

test_that("smlci() refuses what it cannot compute", {
  expect_error(smlci(5, 4), "`x` must not be above `n`")
  expect_error(smlci(-1, 4), "`x` must be whole numbers from 0")
  expect_error(smlci(1.5), "`x` must be whole numbers from 0")
  expect_error(smlci("a"), "`x` must be numeric")
  expect_error(smlci(Inf), "`x` must be finite numbers or NA")
  expect_error(smlci(1, 0), "`n` must be whole numbers from 1")
  expect_error(smlci(1, expo = 0), "`expo` must be positive numbers")
  expect_error(smlci(1, 4, expo = 2), "not both")
  expect_error(smlci(1, method = "cp"), "is for a proportion: give `n`")
  expect_error(smlci(1, 4, method = "byar"), "is for a count: leave `n` out")
  expect_error(smlci(1, 4, method = "exact"), "`method` must be one of")
  expect_error(smlci(1, 4, level = 1), "`level` must be one number in")
  expect_error(smlci(1, 4, per = -1), "`per` must be one positive number")
  expect_error(smlci(1:2, c(4, 5, 6)), "one length, or length 1")
})

y <- c(40, 55, NA, 62, 38, NA, 70, 51, 45, NA,
       30, 35, 41, NA, 28, 33, NA, 39, 36, 31)
d <- rep(c(1, 0), each = 10)

test_that("mnarsn() shifts the missing mean by delta", {
  r <- mnarsn(y, d, delta = c(-5, 0, 5))
  expect_named(r, c("tab", "tip", "bounds", "pobs"))
  expect_named(r[["tab"]], c("delta", "est", "se", "lo", "hi"))
  y1 <- y[1:10][!is.na(y[1:10])]
  y0 <- y[11:20][!is.na(y[11:20])]
  e0 <- mean(y1) - mean(y0)
  v0 <- stats::var(y1) / 7 + stats::var(y0) / 8
  expect_equal(r[["tab"]][["est"]], e0 + 0.3 * c(-5, 0, 5),
               tolerance = 1e-12)
  expect_equal(r[["tab"]][["se"]], sqrt(v0 + 0.021 * c(25, 0, 25)),
               tolerance = 1e-12)
  expect_equal(r[["tab"]][["lo"]],
               r[["tab"]][["est"]] - stats::qnorm(0.975) * r[["tab"]][["se"]])
  expect_equal(r[["pobs"]], c(treated = 0.7, control = 0.8))
  c0 <- mnarsn(y, d, delta = 5, arm = "control")[["tab"]]
  expect_equal(c0[["est"]], e0 - 0.2 * 5, tolerance = 1e-12)
  expect_equal(c0[["se"]], sqrt(v0 + 0.016 * 25), tolerance = 1e-12)
  b <- mnarsn(y, d, delta = 5, arm = "both")[["tab"]]
  expect_equal(b[["est"]], e0 + 0.1 * 5, tolerance = 1e-12)
  # one mean
  o <- mnarsn(y, delta = 2)[["tab"]]
  yo <- y[!is.na(y)]
  expect_equal(o[["est"]], mean(yo) + 0.25 * 2, tolerance = 1e-12)
  expect_equal(o[["se"]], sqrt(stats::var(yo) / 15 + 4 * 0.75 * 0.25 / 20),
               tolerance = 1e-12)
  # the default grid: the observed sd, by quarters
  expect_equal(mnarsn(y)[["tab"]][["delta"]],
               stats::sd(yo) * seq(-1, 1, by = 0.25))
})

test_that("mnarsn() puts an end of the interval on the null at a tip", {
  for (a in c("treated", "control", "both")) {
    t <- mnarsn(y, d, arm = a)[["tip"]]
    expect_named(t, c("down", "up"))
    for (v in t[!is.na(t)]) {
      s <- mnarsn(y, d, delta = v, arm = a)[["tab"]]
      expect_lt(min(abs(c(s[["lo"]], s[["hi"]]))), 1e-9)
    }
  }
  expect_equal(mnarsn(y, d)[["tip"]][["down"]], -21.3819072038662,
               tolerance = 1e-12)
  expect_true(is.na(mnarsn(y, d)[["tip"]][["up"]]))
  # against another null
  t <- mnarsn(y, d, null = 5)[["tip"]][["down"]]
  s <- mnarsn(y, d, delta = t, null = 5)[["tab"]]
  expect_equal(s[["lo"]], 5, tolerance = 1e-9)
  # nothing missing: nothing to shift, no tip
  f <- mnarsn(c(1, 2, 3, 4), c(1, 1, 0, 0))
  expect_true(all(is.na(f[["tip"]])))
  expect_identical(f[["pobs"]], c(treated = 1, control = 1))
})

test_that("mnarsn() gives the worst-case bounds through mtrbnd()", {
  b <- mnarsn(y, d, lim = c(0, 100))[["bounds"]]
  # treated 0.7 * mean 51.571... + 0.3 * (0 or 100); control 0.8, 0.2
  expect_equal(b, c(lower = -11.2, upper = 38.8), tolerance = 1e-12)
  r <- mnarsn(c(1, 0, 0, NA, 1, NA, 0, 0), lim = c(0, 1))
  expect_equal(r[["bounds"]], c(lower = 0.25, upper = 0.5),
               tolerance = 1e-12)
  expect_identical(r[["pobs"]], c(all = 0.75))
  # nothing missing: the bounds meet at the mean
  expect_equal(mnarsn(c(0, 1, 1), lim = c(0, 1))[["bounds"]],
               c(lower = 2 / 3, upper = 2 / 3))
  expect_true(all(is.na(mnarsn(y, d)[["bounds"]])))
})

test_that("mnarsn() refuses what it cannot compute", {
  expect_error(mnarsn(c(1, NA, NA)), "`y` needs two observed values")
  expect_error(mnarsn("a"), "`y` must be numeric")
  expect_error(mnarsn(c(1, Inf, 2)), "`y` must be finite where observed")
  expect_error(mnarsn(y, d[-1]), "`d` must be 0 or 1")
  expect_error(mnarsn(y, d * 2), "`d` must be 0 or 1")
  expect_error(mnarsn(c(1, 2, NA, 4), c(1, 1, 0, 0)),
               "each arm needs two observed values")
  expect_error(mnarsn(y, d, delta = NA), "`delta` must be finite numbers")
  expect_error(mnarsn(y, d, lim = c(1, 0)), "`lim` must be two numbers")
  expect_error(mnarsn(y, d, lim = c(0, 50)), "`y` must lie within `lim`")
  expect_error(mnarsn(y, d, null = NA), "`null` must be one number")
  expect_error(mnarsn(y, d, level = 0), "`level` must be one number in")
  expect_error(mnarsn(y, d, arm = "all"), "`arm` must be one of")
})
