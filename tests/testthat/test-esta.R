# smlci() and mnarsn() (R/esta.R). The interval references come from
# stats 4.6.1 (binom.test(), poisson.test(), and uniroot() at tol 1e-14
# for the mid-p ends), printed with sprintf("%.15g"); the other values
# are the published formulas written out.

test_that("smlci() gives the exact intervals of stats", {
  cp <- smlci(2, 40, method = "cp")
  expect_named(cp, c("x", "est", "lo", "hi"))
  expect_equal(cp[["est"]], 0.05)
  # the interval of stats' binom.test for 2 of 40
  expect_equal(c(cp[["lo"]], cp[["hi"]]),
               c(0.00611364659935084, 0.169196863959418), tolerance = 1e-12)
  g <- smlci(4)
  # the interval of stats' poisson.test for a count of 4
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
  expect_equal(c(w[["lo"]], w[["hi"]]), c(s[["lo"]], s[["hi"]]),
               tolerance = 1e-12)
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
                            stats::qbeta(0.025, 20.5, 0.5)), tolerance = 1e-12)
  expect_equal(j[["hi"]], c(stats::qbeta(0.975, 0.5, 20.5),
                            stats::qbeta(0.975, 5.5, 15.5), 1),
               tolerance = 1e-12)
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
  expect_equal(r[["est"]], 4 / 18250 * 1e5, tolerance = 1e-12)
  expect_equal(r[["lo"]], 1.08986537362633 * 1e5 / 18250, tolerance = 1e-12)
  pc <- smlci(c(0, 3), 25, per = 100)
  expect_equal(pc[["est"]], c(0, 12), tolerance = 1e-12)
  expect_lt(abs(pc[["lo"]][[1L]]), 1e-12)
})

test_that("smlci() recycles, passes NA and checks the level", {
  v <- smlci(c(1, NA, 3), 10, method = "cp")
  expect_true(all(is.na(v[2L, c("est", "lo", "hi")])))
  expect_identical(v[["x"]], c(1, NA, 3))
  expect_equal(v[3L, "lo"], smlci(3, 10, method = "cp")[["lo"]],
               tolerance = 1e-12)
  expect_true(all(is.na(smlci(NA_real_, 5, method = "midp")[c("lo", "hi")])))
  w90 <- smlci(3, 10, level = 0.9)
  w95 <- smlci(3, 10)
  expect_gt(w90[["lo"]], w95[["lo"]])
  expect_true(is.na(smlci(2, expo = NA_real_)[["est"]]))
  # NA alone is logical, a missing count all the same
  expect_identical(smlci(NA, 10), smlci(NA_real_, 10))
  expect_true(all(is.na(smlci(NA, 10)[c("x", "est", "lo", "hi")])))
})

test_that("smlci() gives Wilson's limits 0 and 1 at the ends", {
  # the formula gives (p + z^2 / 2n - z^2 / 2n) / (...) = 0 at x = 0
  expect_identical(smlci(c(0, 3), 10)[["lo"]][[1L]], 0)
  expect_identical(smlci(c(3, 10), 10)[["hi"]][[2L]], 1)
  expect_identical(smlci(0, c(7, 50))[["lo"]], c(0, 0))
})

test_that("smlci() refuses what it cannot compute", {
  expect_error(smlci(5, 4), "`x` must not be above `n`")
  expect_error(smlci(-1, 4), "`x` must be whole numbers from 0")
  expect_error(smlci(1.5), "`x` must be whole numbers from 0")
  expect_error(smlci("a"), "`x` must be numeric")
  expect_error(smlci(integer(0), 4), "`x` must have at least one value")
  expect_error(smlci(1, numeric(0)), "`n` must have at least one value")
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
               r[["tab"]][["est"]] - stats::qnorm(0.975) * r[["tab"]][["se"]],
               tolerance = 1e-12)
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
               stats::sd(yo) * seq(-1, 1, by = 0.25), tolerance = 1e-12)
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
               c(lower = 2 / 3, upper = 2 / 3), tolerance = 1e-12)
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

# hjkipw(), aipwx(), psmtch() and nbreg(). The references: the estimators
# written out with base R below; Matching 4.10.15 (Match(), estimand
# "ATT", replace = TRUE, ties = TRUE, Var.calc = 1, distance.tolerance =
# 0, on the logit of the score) for the matching estimate and its
# Abadie-Imbens standard error; MASS 7.3.65 (glm.nb(), epsilon 1e-14,
# maxit 200) for the negative binomial fit; printed with
# sprintf("%.15g").

set.seed(3)
ni <- 400
xi <- rnorm(ni)
pe <- plogis(0.5 * xi)
di <- rbinom(ni, 1, pe)
yi <- 1 + 2 * di + xi + rnorm(ni)

test_that("hjkipw() gives Horvitz-Thompson and Hajek with their IF", {
  h <- hjkipw(yi, di, pe)
  expect_named(h, c("method", "term", "est", "se", "lo", "hi"))
  expect_identical(h[["term"]], rep(c("mu1", "mu0", "ate"), 2))
  w1 <- di / pe
  w0 <- (1 - di) / (1 - pe)
  ht <- c(mean(w1 * yi), mean(w0 * yi))
  hj <- c(sum(w1 * yi) / sum(w1), sum(w0 * yi) / sum(w0))
  expect_equal(h[["est"]], c(ht, ht[1] - ht[2], hj, hj[1] - hj[2]),
               tolerance = 1e-12)
  f1 <- w1 * yi - ht[1]
  f0 <- w0 * yi - ht[2]
  g1 <- w1 * (yi - hj[1])
  g0 <- w0 * (yi - hj[2])
  se <- vapply(list(f1, f0, f1 - f0, g1, g0, g1 - g0),
               function(f) sqrt(sum(f^2)) / ni, 0)
  expect_equal(h[["se"]], se, tolerance = 1e-12)
  expect_equal(h[["lo"]], h[["est"]] - stats::qnorm(0.975) * h[["se"]],
               tolerance = 1e-12)
  # the same from the weights of cipw()
  expect_equal(hjkipw(yi, di, w = cipw(di, pe)), h, tolerance = 1e-12)
})

test_that("hjkipw() gives the effect on the treated", {
  a <- hjkipw(yi, di, pe, tgt = "att")
  r <- (1 - di) * pe / (1 - pe)
  n1 <- sum(di)
  m1 <- sum(di * yi) / n1
  ht0 <- sum(r * yi) / n1
  hj0 <- sum(r * yi) / sum(r)
  expect_equal(a[["est"]], c(m1, ht0, m1 - ht0, m1, hj0, m1 - hj0),
               tolerance = 1e-12)
  p1 <- n1 / ni
  f1 <- di * (yi - m1) / p1
  f0 <- (r * yi - di * ht0) / p1
  g0 <- r * (yi - hj0) / p1
  expect_equal(a[["se"]][c(3L, 6L)],
               sqrt(c(sum((f1 - f0)^2), sum((f1 - g0)^2))) / ni,
               tolerance = 1e-12)
})

test_that("hjkipw()'s Hajek estimate is cbatt()'s with the same scores", {
  for (t in c("ate", "att")) {
    b <- cbatt(yi, di, xi, est = "ipw", tgt = t, ps = pe, reps = 0)
    h <- hjkipw(yi, di, pe, tgt = t)
    expect_equal(h[["est"]][[6L]], b[["res"]][["est"]], tolerance = 1e-12)
  }
})

test_that("hjkipw() trims the scores as cipw() does", {
  p <- c(0.001, 0.5, 0.999, 0.5, 0.3, 0.7)
  h <- hjkipw(c(1, 2, 3, 4, 5, 6), c(1, 1, 0, 0, 1, 0), p, trim = 0.1)
  q <- c(0.1, 0.5, 0.9, 0.5, 0.3, 0.7)
  expect_equal(h, hjkipw(c(1, 2, 3, 4, 5, 6), c(1, 1, 0, 0, 1, 0), q,
                         trim = 0.1), tolerance = 1e-12)
})

test_that("hjkipw() refuses what it cannot compute", {
  expect_error(hjkipw(yi, di), "give `ps` or `w`, one of the two")
  expect_error(hjkipw(yi, di, pe, w = 1 / pe), "one of the two")
  expect_error(hjkipw(yi, di, pe * 2), "`ps` must be propensities from 0")
  expect_error(hjkipw(yi, di, c(NA, pe[-1])), "`ps` must be finite")
  expect_error(hjkipw(yi, di, w = rep(0.5, ni)), "`w` must be inverse")
  # all scores 0 or 1: no overlap, refused rather than clamped to trim
  m <- "`ps` must have a score strictly between 0 and 1: all are 0 or 1"
  expect_error(hjkipw(yi, di, rep(0, ni)), m, fixed = TRUE)
  expect_error(hjkipw(yi, di, di), m, fixed = TRUE)
  expect_silent(hjkipw(yi, di, replace(di, 1, 0.5)))
  expect_error(hjkipw(c(NA, yi[-1]), di, pe), "`y` must be finite numbers")
  expect_error(hjkipw(yi, di + 1, pe), "`d` must be 0 or 1")
  expect_error(hjkipw(1:4, c(1, 0, 0, 0), rep(0.5, 4)),
               "each arm needs two units")
  expect_error(hjkipw(yi, di, pe, trim = 0.5), "`trim` must be one number")
  expect_error(hjkipw(yi, di, pe, tgt = "atc"), "`tgt` must be one of")
  expect_error(hjkipw(yi, di, pe, level = 2), "`level` must be one number")
})

set.seed(4)
na <- 500
xa <- cbind(age = rnorm(na), prior = rpois(na, 2))
da <- rbinom(na, 1, plogis(0.4 * xa[, 1]))
ya <- 1 + 1.5 * da + xa[, 1] + 0.3 * xa[, 2] + rnorm(na)

test_that("aipwx() fits the nuisances and corrects them", {
  a <- aipwx(ya, da, x = xa)
  expect_named(a, c("tab", "ps", "m1", "m0"))
  expect_identical(a[["tab"]][["term"]], c("mu1", "mu0", "ate"))
  e <- stats::fitted(stats::glm(da ~ xa, family = stats::binomial))
  xd <- data.frame(xa)
  m1 <- stats::predict(stats::lm(ya ~ age + prior, xd, subset = da == 1),
                       xd)
  m0 <- stats::predict(stats::lm(ya ~ age + prior, xd, subset = da == 0),
                       xd)
  expect_equal(a[["ps"]], unname(e), tolerance = 1e-8)
  expect_equal(a[["m1"]], unname(m1), tolerance = 1e-10)
  ec <- pmin(pmax(e, 0.025), 0.975)
  p1 <- m1 + da * (ya - m1) / ec
  p0 <- m0 + (1 - da) * (ya - m0) / (1 - ec)
  s <- list(p1, p0, p1 - p0)
  expect_equal(a[["tab"]][["est"]], vapply(s, mean, 0), tolerance = 1e-8)
  expect_equal(a[["tab"]][["se"]], vapply(s, stats::sd, 0) / sqrt(na),
               tolerance = 1e-8)
})

test_that("aipwx() with given nuisances is dmlx()'s aipw score", {
  a <- aipwx(ya, da, x = xa)
  g <- aipwx(ya, da, ps = a[["ps"]], m1 = a[["m1"]], m0 = a[["m0"]])
  expect_equal(g[["tab"]], a[["tab"]], tolerance = 1e-12)
  r <- dmlx(ya, da, xa, "aipw", fold = rep_len(1:2, na),
            pred = cbind(a[["m0"]], a[["m1"]], a[["ps"]]), trim = 0.025)
  expect_equal(g[["tab"]][["est"]][[3L]], r[["coef"]], tolerance = 1e-12)
  expect_equal(g[["tab"]][["se"]][[3L]], r[["se"]], tolerance = 1e-12)
  # a mix: the score given, the outcome models fitted
  h <- aipwx(ya, da, ps = a[["ps"]], x = xa)
  expect_equal(h[["tab"]], a[["tab"]], tolerance = 1e-12)
})

test_that("aipwx() fits logistic outcome models for a binary outcome", {
  rb <- rbinom(na, 1, plogis(-1 + 0.8 * da + 0.5 * xa[, 1]))
  a <- aipwx(rb, da, x = xa, fam = "binomial")
  xd <- data.frame(xa)
  m1 <- stats::predict(stats::glm(rb ~ age + prior, stats::binomial, xd,
                                  subset = da == 1), xd, type = "response")
  expect_equal(a[["m1"]], unname(m1), tolerance = 1e-8)
  expect_true(all(a[["m0"]] > 0 & a[["m0"]] < 1))
  expect_error(aipwx(ya, da, x = xa, fam = "binomial"), "must be 0 or 1")
})

test_that("aipwx() refuses what it cannot compute", {
  expect_error(aipwx(ya, da), "`x` is needed to fit `ps`")
  expect_error(aipwx(ya, da, ps = rep(0.5, na)), "`x` is needed to fit `m1`")
  expect_error(aipwx(ya, da, x = letters), "`x` must be numeric columns")
  expect_error(aipwx(ya, da, x = xa[-1, ]), "`x` must be numeric columns")
  expect_error(aipwx(ya, da, x = cbind(xa, xa[, 1])), "collinear")
  expect_error(aipwx(ya, da, ps = rep(2, na), x = xa), "`ps` must be")
  expect_error(aipwx(ya, da, m1 = 1, x = xa), "`m1` must be finite")
  expect_error(aipwx(ya, da, x = xa, trim = 0), "`trim` must be one")
  expect_error(aipwx(ya, da, x = xa, fam = "poisson"), "`fam` must be one")
})

set.seed(5)
nm <- 300
xm <- rnorm(nm)
pm <- plogis(-0.8 + 0.7 * xm)
dm <- rbinom(nm, 1, pm)
ym <- 2 * dm + xm + rnorm(nm)

test_that("psmtch() equals Match() of Matching, estimate and AI error", {
  ref <- list(c(1.84810528710497, 0.196574599411592),
              c(1.94826577218428, 0.159890343810679),
              c(2.02967430880176, 0.144610133467067))
  for (k in 1:3) {
    m <- psmtch(dm, pm, ym, k = k)
    expect_named(m, c("res", "pairs", "w", "keep", "width"))
    expect_equal(c(m[["res"]][["est"]], m[["res"]][["se"]]), ref[[k]],
                 tolerance = 1e-10)
    expect_identical(nrow(m[["pairs"]]), as.integer(k * sum(dm)))
  }
})

test_that("psmtch() matches the nearest controls within the caliper", {
  m <- psmtch(dm, pm, ym, k = 2, calip = 0.2)
  l <- stats::qlogis(pm)
  expect_equal(m[["width"]], 0.2 * stats::sd(l), tolerance = 1e-12)
  expect_true(all(m[["pairs"]][["dist"]] <= m[["width"]]))
  # each treated unit's matches are its nearest controls
  p <- m[["pairs"]]
  i <- p[["treated"]][[1L]]
  dd <- abs(l[dm == 0] - l[[i]])
  expect_equal(sort(p[["dist"]][p[["treated"]] == i]),
               sort(dd)[1:2], tolerance = 1e-12)
  # the weights: 1 per treated unit matched, the controls' sum to it
  expect_equal(sum(m[["w"]][dm == 0]), m[["res"]][["n1"]], tolerance = 1e-12)
  expect_identical(m[["keep"]], m[["w"]] > 0)
  expect_identical(m[["res"]][["nun"]] + m[["res"]][["n1"]],
                   as.numeric(sum(dm)))
  # without an outcome, the matching only
  s <- psmtch(dm, pm, k = 2, calip = 0.2)
  expect_true(is.na(s[["res"]][["est"]]))
  expect_identical(s[["pairs"]], m[["pairs"]])
  # a caliper no pair meets
  expect_error(psmtch(c(1, 0, 0), c(0.9, 0.1, 0.2), calip = 1e-6),
               "no treated unit has a control within the caliper")
})

test_that("psmtch() refuses what it cannot compute", {
  expect_error(psmtch(c(1, 1, 0), c(0.5, 0.5, 0.5)), "two controls")
  expect_error(psmtch(dm, pm * 0), "strictly between 0 and 1")
  expect_error(psmtch(dm, pm[-1]), "`ps` must be finite numbers")
  expect_error(psmtch(dm, pm, ym[-1]), "`y` must be finite numbers")
  expect_error(psmtch(dm, pm, k = 0), "`k` must be one whole number")
  expect_error(psmtch(dm, pm, k = 1e4), "`k` must be one whole number")
  expect_error(psmtch(dm, pm, calip = -1), "`calip` must be one positive")
  expect_error(psmtch(c(1, NA, 0), c(0.5, 0.5, 0.5)), "`d` must be 0 or 1")
  expect_error(psmtch(dm, pm, level = 0), "`level` must be one number")
})

yn <- c(0, 15, 1, 22, 0, 2, 12, 1, 0, 5, 9, 2, 0, 7, 4, 1, 6, 0, 3, 3)
x1 <- c(0.2, 0.5, 0.1, 0.9, 0.3, 0.4, 1.2, 0.2, 0.1, 0.8, 0.7, 0.6, 0.3,
        1.1, 0.5, 0.4, 0.9, 0.2, 1.3, 0.6) / 3
x2 <- rep(c(0, 1), 10)
en <- c(1.2, 0.8, 1, 1.5, 0.9, 1.1, 2, 0.7, 1, 1.3, 1.4, 0.9, 0.6, 1.8, 1,
        0.8, 1.2, 0.5, 2.2, 1)

test_that("nbreg() equals glm.nb() of MASS", {
  r <- nbreg(yn, data.frame(x2, x1), expo = en)
  expect_named(r[["coef"]],
               c("term", "est", "se", "z", "p", "irr", "lo", "hi"))
  expect_identical(r[["coef"]][["term"]], c("(Intercept)", "x2", "x1"))
  expect_equal(r[["coef"]][["est"]],
               c(-0.462847357758699, 0.893668914257246, 5.7862387157424),
               tolerance = 1e-8)
  expect_equal(r[["coef"]][["se"]],
               c(0.584332839631041, 0.470423200318353, 1.94693599248748),
               tolerance = 1e-8)
  expect_equal(r[["theta"]], 1.44793228453078, tolerance = 1e-8)
  expect_equal(r[["setheta"]], 0.661957497030998, tolerance = 1e-6)
  expect_equal(r[["loglik"]], -46.129702217528, tolerance = 1e-10)
  # glm(poisson)'s log-likelihood
  expect_equal(r[["llpois"]], -62.7279082908113, tolerance = 1e-10)
  expect_equal(r[["lr"]], 2 * (r[["loglik"]] - r[["llpois"]]),
               tolerance = 1e-12)
  expect_equal(r[["plr"]], 0.5 * stats::pchisq(r[["lr"]], 1,
                                               lower.tail = FALSE),
               tolerance = 1e-12)
  expect_equal(r[["alpha"]], 1 / r[["theta"]], tolerance = 1e-12)
  expect_equal(r[["sealpha"]], r[["setheta"]] / r[["theta"]]^2,
               tolerance = 1e-12)
  cf <- r[["coef"]]
  expect_equal(cf[["irr"]], exp(cf[["est"]]), tolerance = 1e-12)
  expect_equal(cf[["lo"]], exp(cf[["est"]] - stats::qnorm(0.975) * cf[["se"]]),
               tolerance = 1e-12)
  expect_equal(cf[["z"]], cf[["est"]] / cf[["se"]], tolerance = 1e-12)
  expect_true(r[["conv"]])
  expect_identical(r[["n"]], 20L)
  # the search ends at the maximum in alpha, not a rounding short of it:
  # the score in log(alpha) at the fit is zero (4.7e-8 when the step was
  # halved on a fall of the likelihood in its last digits)
  mu <- exp(.eslin(cbind(x2, x1), cf[["est"]], log(en)))
  expect_lt(abs(.esnbg(log(r[["alpha"]]), yn, mu)[[1L]]), 1e-10)
  # an intercept only, and a vector as x
  r0 <- nbreg(yn)
  expect_equal(r0[["coef"]][["est"]], 1.53686721959926, tolerance = 1e-10)
  expect_equal(r0[["theta"]], 0.671226859217427, tolerance = 1e-8)
  expect_identical(nbreg(yn, x1)[["coef"]][["term"]], c("(Intercept)", "x1"))
})

test_that("nbreg() equals cntreg()'s negative binomial fit", {
  r <- nbreg(yn, data.frame(x2, x1), expo = en)
  k <- cntreg(yn, x2, adj = data.frame(x1), expo = en)
  nb <- k[["coef"]][k[["coef"]][["fit"]] == "nb", ]
  expect_equal(r[["coef"]][["est"]], nb[["est"]], tolerance = 1e-6)
  f <- k[["fit"]][k[["fit"]][["fit"]] == "nb", ]
  expect_equal(r[["theta"]], f[["theta"]], tolerance = 1e-6)
  expect_equal(r[["loglik"]], f[["loglik"]], tolerance = 1e-8)
})

test_that("nbreg() falls back to Poisson without overdispersion", {
  r <- nbreg(c(1, 2, 1, 2, 1, 2, 1, 2), c(0, 0, 0, 0, 1, 1, 1, 1))
  expect_identical(r[["alpha"]], 0)
  expect_identical(r[["theta"]], Inf)
  expect_true(is.na(r[["setheta"]]))
  expect_identical(r[["lr"]], 0)
  expect_identical(r[["plr"]], 1)
  expect_identical(r[["loglik"]], r[["llpois"]])
  g <- stats::glm(c(1, 2, 1, 2, 1, 2, 1, 2) ~ c(0, 0, 0, 0, 1, 1, 1, 1),
                  family = stats::poisson,
                  control = stats::glm.control(epsilon = 1e-14))
  expect_equal(r[["coef"]][["se"]], unname(sqrt(diag(stats::vcov(g)))),
               tolerance = 1e-8)
})

test_that("nbreg() refuses what it cannot fit", {
  expect_error(nbreg(c(0, 0, 0)), "`y` has no events")
  expect_error(nbreg(c(1, -1, 2)), "`y` must be whole numbers from 0")
  expect_error(nbreg(c(1, 1.5, 2)), "`y` must be whole numbers from 0")
  expect_error(nbreg(c(1, NA, 2)), "`y` must be finite numbers")
  expect_error(nbreg(yn, x1[-1]), "`x` must be numeric columns")
  expect_error(nbreg(yn, cbind(x1, x1)), "collinear")
  # x = 1 only where y > 0: the coefficient runs off to infinity
  expect_error(nbreg(c(0, 0, 0, 0, 9, 0, 0), c(0, 0, 0, 0, 1, 0, 0)),
               "no finite fit \\(a covariate separates the zero counts\\)")
  expect_error(nbreg(yn, expo = -en), "`expo` must be positive")
  expect_error(nbreg(yn, tol = 0), "`tol` must be one positive number")
  expect_error(nbreg(yn, maxit = 0.5), "`maxit` must be one whole number")
  expect_error(nbreg(yn, level = 1), "`level` must be one number")
  # the steps stop at maxit, and say so
  expect_false(nbreg(yn, x1, maxit = 1)[["conv"]])
})
