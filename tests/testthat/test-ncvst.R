# ncvst() (R/ncv.R): the state-level guide of Moore and Berzofsky (2023).
# The expected values are its formulas by hand: the Taylor variance of
# the linearised values summed by first-stage unit (section 4.2), the
# criteria of its section 2 at and on both sides of their bounds, and the
# tests of its section 5. The designs are made up.

# Three years of 12 interviews: strata 1 to 3 with two first-stage units
# each; area C only in unit 1 of stratum 3, one interview a year without
# an area; a series of 7 (p05), a property crime (p19), a victimisation
# abroad (p25) and one of an interview without an area (p35).
stx <- function() {
  pop <- data.frame(
    IDPER = sprintf("p%02d", 1:36), IDHH = sprintf("h%02d", 1:36),
    YEARQ = rep(2017:2019, each = 12) + 0.1,
    WGTPERCY = rep(c(900, 1100, 1000, 1200, 800, 1000, 1300, 700, 950,
                     1050, 1150, 850), 3),
    V2117 = rep(rep(1:3, each = 4), 3), V2118 = rep(c(1, 1, 2, 2), 9),
    AREA = rep(c("A", "B", "A", "B", "A", "B", "A", "B", "C", "C", NA,
                 "A"), 3)
  )
  inc <- data.frame(
    IDPER = c("p01", "p02", "p05", "p14", "p15", "p19", "p21", "p25",
              "p28", "p31", "p36", "p35"),
    WGTVICCY = c(1800, 2200, 1600, 2000, 2100, 2400, 1900, 1700, 2300,
                 2500, 1500, 1000),
    V4016 = c(1, 1, 7, rep(1, 9)), V4017 = c(1, 1, 2, rep(1, 9)),
    V4018 = NA, V4019 = c(NA, NA, 2, rep(NA, 9)),
    V4529 = c(17, 20, 11, 1, 5, 40, 14, 12, 20, 17, 2, 13),
    V4022 = c(3, 3, 3, 3, 3, 3, 3, 1, 3, 3, 3, 3),
    V4399 = c(1, 2, 1, 1, 2, 1, 1, 1, 2, 1, 2, 1)
  )
  i <- match(inc$IDPER, pop$IDPER)
  inc$IDHH <- pop$IDHH[i]
  inc$YEARQ <- pop$YEARQ[i]
  list(pop = pop, inc = inc)
}

# The series-adjusted victimisation weights of each interview: the
# victimisations of the codes, in the United States, with chr those
# reported to the police.
hy <- function(f, codes = 1:20, chr = FALSE) {
  k <- f$inc$V4529 %in% codes & f$inc$V4022 != 1
  if (chr) k <- k & f$inc$V4399 == 1
  ns <- ifelse(f$inc$V4017 == 2, f$inc$V4016, 1)
  v <- f$inc$WGTVICCY * ns * k
  vapply(f$pop$IDPER, function(p) sum(v[f$inc$IDPER == p]), 0,
         USE.NAMES = FALSE)
}

# The Taylor variance of section 4.2: the values z summed by first-stage
# unit, n_h / (n_h - 1) times the squares about the stratum's mean.
tsl <- function(z, st, ps) {
  u <- tapply(z, paste(st, ps), sum)
  h <- sub(" .*", "", names(u))
  sum(vapply(split(u, h), function(x) {
    length(x) / (length(x) - 1) * sum((x - mean(x))^2)
  }, 0))
}

# The linearised values of the rate (ratio of y to w) of the interviews
# in, 0 elsewhere, and the rate.
lin <- function(y, w, i) {
  r <- sum(y[i]) / sum(w[i])
  list(r = r, z = ifelse(i, (y - r * w) / sum(w[i]), 0))
}

test_that("ncvst() gives the guide's rates, totals and percentages", {
  f <- stx()
  p <- f$pop
  y <- hy(f)
  ar <- ifelse(is.na(p$AREA), "-", p$AREA)
  r <- ncvst(f$inc, p, "AREA")
  e <- r$est
  expect_identical(e$group, c("A", "B", "C"))
  expect_identical(e$pool, rep("2017-2019", 3))
  for (k in c("A", "B", "C")) {
    h <- lin(y, p$WGTPERCY, ar == k)
    j <- match(k, e$group)
    expect_equal(e$rate[[j]], 1000 * h$r, tolerance = 1e-13)
    expect_equal(e$se[[j]], 1000 * sqrt(tsl(h$z, p$V2117, p$V2118)),
                 tolerance = 1e-12)
  }
  # the series of 7 counts 7; the victimisation abroad and the property
  # crime are left out
  expect_identical(e$nvic, c(11, 3, 1))
  expect_equal(e$n, c(15, 12, 6), tolerance = testthat_tolerance())
  expect_equal(e$df, rep(3, 3), tolerance = testthat_tolerance())
  expect_identical(e$ny, rep(3L, 3))
  # the same as ncvrt(by = ) where the rules coincide (one Year Group)
  n <- ncvrt(f$inc, p, by = "AREA", pool = 2017:2019, ygrp = c(2016, 2026))
  n <- n[n$group != "(missing)", ]
  expect_equal(e$rate, n$rate, tolerance = 1e-13)
  expect_equal(e$se, n$se, tolerance = 1e-13)
  expect_equal(e$lo, n$lo, tolerance = 1e-13)
  expect_equal(e$hi, n$hi, tolerance = 1e-13)
  # totals: the annual average, the weights divided by the 3 years
  t <- ncvst(f$inc, p, "AREA", est = "total")$est
  for (k in c("A", "B", "C")) {
    j <- match(k, t$group)
    i <- ar == k
    expect_equal(t$total[[j]], sum(y[i]) / 3, tolerance = 1e-14)
    expect_equal(t$se[[j]], sqrt(tsl(ifelse(i, y / 3, 0), p$V2117, p$V2118)),
                 tolerance = 1e-12)
  }
  nt <- ncvrt(f$inc, p, by = "AREA", pool = 2017:2019, ygrp = c(2016, 2026),
              est = "total")
  nt <- nt[nt$group != "(missing)", ]
  expect_equal(t$total * 3, nt$total, tolerance = 1e-14)
  expect_equal(t$cv, nt$cv, tolerance = 1e-13)
  # percentages reported to the police
  q <- ncvst(f$inc, p, "AREA", est = "pc", chr = "V4399")$est
  ya <- hy(f, chr = TRUE)
  for (k in c("A", "B", "C")) {
    j <- match(k, q$group)
    i <- ar == k
    pc <- sum(ya[i]) / sum(y[i])
    z <- ifelse(i, (ya - pc * y) / sum(y[i]), 0)
    expect_equal(q$pc[[j]], 100 * pc, tolerance = 1e-13)
    expect_equal(q$se[[j]], 100 * sqrt(tsl(z, p$V2117, p$V2118)),
                 tolerance = 1e-12)
    expect_equal(q$cv[[j]], 100 * q$se[[j]] / q$pc[[j]], tolerance = 1e-14)
  }
  np <- ncvpc(f$inc, p, "V4399", 1, by = "AREA", pool = 2017:2019,
              ygrp = c(2016, 2026))
  np <- np[np$group != "(missing)", ]
  expect_equal(q$pc, np$pc, tolerance = 1e-13)
  expect_equal(q$se, np$se, tolerance = 1e-13)
})

test_that("ncvst() keeps the guide's strata where ncvrt() needs Year Groups", {
  f <- stx()
  expect_error(ncvrt(f$inc, f$pop, by = "AREA", pool = 2017:2019,
                     ygrp = c(1993, 1997, 2006, 2016)),
               "year 2017 is in no Year Group")
  a <- ncvst(f$inc, f$pop, "AREA")$est
  b <- ncvst(f$inc, f$pop, "AREA", ygrp = c(2016, 2026))$est
  expect_equal(a$se, b$se, tolerance = 1e-13)
  # two Year Groups: the strata of ncvrt()
  g <- ncvst(f$inc, f$pop, "AREA", ygrp = c(2016, 2018, 2026))$est
  n <- ncvrt(f$inc, f$pop, by = "AREA", pool = 2017:2019,
             ygrp = c(2016, 2018, 2026))
  n <- n[n$group != "(missing)", ]
  expect_equal(g$se, n$se, tolerance = 1e-13)
  expect_equal(g$df, n$df, tolerance = testthat_tolerance())
  expect_false(isTRUE(all.equal(g$se, a$se)))
})

test_that("ncvst() handles areas without victimisations and missing codes", {
  f <- stx()
  # code 2 (rape): only p36 (area A); B and C have none
  r <- ncvst(f$inc, f$pop, "AREA", type = 2)$est
  expect_identical(r$rate[2:3], c(0, 0))
  expect_true(all(is.na(r$cv[2:3])))
  expect_true(all(r$hirse[2:3]))
  expect_true(all(is.nan(r$top[2:3])))
  expect_true(all(is.na(r$outl[2:3])))
  expect_identical(r$asd[2:3], rep("2.4 2.5", 2))
  expect_identical(r$top[[1L]], 100)
  expect_identical(r$vrd, c("pause", "flag", "flag"))
  q <- ncvst(f$inc, f$pop, "AREA", type = 2, est = "pc",
             chr = "V4399")$est
  expect_true(all(is.nan(q$pc[2:3])))
  expect_true(all(q$flag))
  # the interviews without an area: no row, but in the design (p35's
  # victimisation is in no area's estimate)
  expect_false("(missing)" %in% r$group)
  expect_error(ncvst(f$inc, transform(f$pop, AREA = NA), "AREA"),
               "`by` holds no area code in the interviews of `pop`")
})

test_that("ncvst() flags small samples, high RSEs and outliers at the bounds", {
  f <- stx()
  e <- function(...) ncvst(f$inc, f$pop, "AREA", ...)$est
  # section 2.4: 10 or fewer sample cases; area A has 11
  expect_identical(e()$small, c(FALSE, TRUE, TRUE))
  expect_true(e(nmin = 11)$small[[1L]])
  expect_false(e(nmin = 10.9)$small[[1L]])
  # section 2.5: an RSE of 50% or greater
  cv <- e()$cv[[1L]]
  expect_true(e(cvmax = cv)$hirse[[1L]])
  expect_false(e(cvmax = cv * (1 + 1e-12))$hirse[[1L]])
  expect_true(e(cvmax = cv * (1 - 1e-12))$hirse[[1L]])
  # section 2.6: the largest interview's share
  y <- hy(f)
  ar <- .naeq(f$pop$AREA, "A")
  expect_equal(e()$top[[1L]], 100 * max(y[ar]) / sum(y[ar]),
               tolerance = 1e-15)
  expect_identical(e()$top[[1L]], 100 * 11200 / 19100)
})

# One area X in one year: interview k with the victimisation weights v[[k]]
# (each a victimisation of one), all of weight 1000.
flat <- function(v) {
  n <- length(v)
  pop <- data.frame(
    IDPER = sprintf("q%02d", seq_len(n)), IDHH = sprintf("g%02d", seq_len(n)),
    YEARQ = 2020.1, WGTPERCY = 1000, V2117 = rep(1:2, length.out = n),
    V2118 = rep(c(1, 1, 2, 2), length.out = n), AREA = "X"
  )
  k <- rep(seq_len(n), lengths(v))
  inc <- data.frame(
    IDPER = pop$IDPER[k], IDHH = pop$IDHH[k], YEARQ = 2020.1,
    WGTVICCY = unlist(v), V4016 = 1, V4017 = 1, V4018 = NA, V4019 = NA,
    V4529 = 17, V4022 = 3
  )
  list(pop = pop, inc = inc)
}

test_that("ncvst() reproduces the guide's outlier example and its bounds", {
  # section 2.6, p. 9: 12 victimisations of weight 1,500 among 60,000,
  # "18,000, or 30%"
  f <- flat(c(list(rep(1500, 12)), as.list(rep(2000, 21))))
  r <- ncvst(f$inc, f$pop, "AREA", est = "total")$est
  expect_identical(r$total, 60000)
  expect_identical(r$top, 30)
  expect_true(r$outl)
  expect_identical(r$vrd, "flag")
  # exactly 20%: flagged; just below: not
  g <- function(v) {
    ncvst(flat(v)$inc, flat(v)$pop, "AREA", nmin = 0, cvmax = 1e9)$est
  }
  expect_true(g(as.list(rep(2000, 5)))$outl)
  expect_identical(g(as.list(rep(2000, 5)))$top, 20)
  expect_false(g(as.list(c(rep(2000, 5), 1)))$outl)
  # 50%: "give pause"; just below: flagged only
  expect_identical(g(list(5000, 2500, 2500, numeric()))$vrd, "pause")
  expect_identical(g(list(4999, 2501, 2500, numeric()))$vrd, "flag")
  expect_identical(g(list(4999, 2501, 2500, numeric()))$mit,
                   "more years > collapse > exclude")
  # nothing noted: the verdict "none", no mitigation
  n <- g(as.list(rep(1000, 12)))
  expect_identical(n$vrd, "none")
  expect_identical(n$mit, "")
  expect_false(n$flag)
})

test_that("ncvst() codes coverage on the scale of table A.1", {
  f <- stx()
  wt <- c(49, 50, 74, 75, 89.9, 90, 110, 110.01, 125, 125.01, 150, 150.01)
  cv <- data.frame(area = "A", sub = letters[1:12], wt = wt, ctl = 100)
  r <- ncvst(f$inc, f$pop, "AREA", cov = cv)
  expect_identical(r$cov$ratio, wt / 100)
  expect_identical(r$cov$code, c(-3, -2, -2, -1, -1, 0, 0, 1, 1, 2, 2, 3))
  expect_identical(r$cov$flag, r$cov$code != 0)
  expect_identical(r$est$cov, c(TRUE, NA, NA))
  expect_identical(r$est$asd, c("2.1 2.4 2.5 2.6", "2.4 2.5 2.6",
                                "2.4 2.5 2.6"))
  # only ratios within 0.90 to 1.1: not flagged
  ok <- ncvst(f$inc, f$pop, "AREA", cov = cv[6:7, ])$est
  expect_false(ok$cov[[1L]])
  # poor coverage alone: "caution", collapse then exclude
  x <- flat(as.list(rep(1000, 12)))
  c1 <- ncvst(x$inc, x$pop, "AREA", nmin = 0, cvmax = 1e9,
              cov = data.frame(area = "X", sub = "s", wt = 89, ctl = 100))$est
  expect_identical(c1$vrd, "caution")
  expect_identical(c1$mit, "collapse > exclude")
  expect_false(c1$flag)
})

test_that("ncvst() gives response rates and the guide's relative bias", {
  f <- stx()
  rs <- data.frame(
    area = c(rep("A", 8), "B", "B"), var = c(rep("age", 8), "sex", "sex"),
    lvl = c(letters[1:8], "male", "female"), elig = 100,
    resp = c(49, 50, 59, 60, 69, 70, 79, 80, 48, 52)
  )
  r <- ncvst(f$inc, f$pop, "AREA", rsp = rs)
  # table A.3: 1 below 50%, ..., 5 from 80%
  expect_identical(r$rsp$code, c(1, 2, 2, 3, 3, 4, 4, 5, 1, 2))
  expect_identical(r$rsp$rr, rs$resp)
  expect_identical(r$rsp$rrf, rs$resp < 70)
  # section 2.3, p. 7: 48% of respondents male, 50% of the sample:
  # a relative bias of -4%
  expect_identical(r$rsp$rb[9:10], c(-4, 4))
  expect_identical(r$rsp$pr[9:10], c(48, 52))
  expect_identical(r$rsp$ps[9:10], c(50, 50))
  a <- 100 * rs$resp[1:8] / sum(rs$resp[1:8])
  expect_equal(r$rsp$rb[1:8], 100 * (a - 12.5) / 12.5, tolerance = 1e-14)
  # no bound of the guide: relative bias not assessed without rbmax
  expect_true(all(is.na(r$rsp$rbf)))
  expect_identical(r$est$rb, rep(NA, 3))
  expect_identical(r$est$rr, c(TRUE, TRUE, NA))
  expect_identical(r$est$asd[1:2], rep("2.2 2.4 2.5 2.6", 2))
  b <- ncvst(f$inc, f$pop, "AREA", rsp = rs[9:10, ], rbmax = 4)
  expect_identical(b$rsp$rbf, c(FALSE, FALSE))
  expect_identical(b$est$rb, c(NA, FALSE, NA))
  expect_identical(b$est$asd[[2L]], "2.2 2.3 2.4 2.5 2.6")
  b <- ncvst(f$inc, f$pop, "AREA", rsp = rs[9:10, ], rbmax = 3.9)
  expect_identical(b$rsp$rbf, c(TRUE, TRUE))
  expect_true(b$est$rb[[2L]])
  # the bound of rrmin: 49 not below 49
  expect_identical(ncvst(f$inc, f$pop, "AREA", rsp = rs,
                         rrmin = 49)$est$rr, c(FALSE, TRUE, NA))
  x <- flat(as.list(rep(1000, 12)))
  c1 <- ncvst(x$inc, x$pop, "AREA", nmin = 12, cvmax = 1e9,
              rsp = data.frame(area = "X", var = "v", lvl = "l", elig = 10,
                               resp = 6))$est
  expect_identical(c1$vrd, "flag")
  expect_identical(c1$mit, "more years > collapse > exclude")
})

test_that("ncvst() tests areas against each other and periods over time", {
  f <- stx()
  p <- f$pop
  y <- hy(f)
  w <- p$WGTPERCY
  ar <- ifelse(is.na(p$AREA), "-", p$AREA)
  yr <- floor(p$YEARQ)
  r <- ncvst(f$inc, p, "AREA", test = TRUE)$cmp
  expect_identical(paste(r$ga, r$gb), c("A B", "A C", "B C"))
  # section 5.2: two domains of one sample
  a <- lin(y, w, ar == "A")
  b <- lin(y, w, ar == "B")
  se <- 1000 * sqrt(tsl(a$z - b$z, p$V2117, p$V2118))
  expect_equal(r$diff[[1L]], 1000 * (a$r - b$r), tolerance = 1e-13)
  expect_equal(r$se[[1L]], se, tolerance = 1e-12)
  expect_equal(r$t[[1L]], r$diff[[1L]] / r$se[[1L]], tolerance = 1e-14)
  expect_equal(r$df[[1L]], 3, tolerance = testthat_tolerance())
  expect_equal(r$p[[1L]], 2 * pt(-abs(r$t[[1L]]), 3), tolerance = 1e-14)
  # the difference and its standard error are those of ncvdf()
  n <- ncvdf(f$inc, p, 2017:2019, 2017:2019, by = "AREA",
             grp = c("A", "B"), ygrp = c(2016, 2026))
  expect_equal(r$diff[[1L]], n$diff, tolerance = 1e-13)
  expect_equal(r$se[[1L]], n$se, tolerance = 1e-13)
  # section 5.3: overlapping periods, the stacked file
  s <- ncvst(f$inc, p, "AREA", pool = list(2017:2018, 2018:2019),
             test = TRUE)$cmp
  expect_identical(nrow(s), 3L + 3L + 3L)
  k <- s[s$ga == "A" & s$a != s$b, ]
  a <- lin(y, w, ar == "A" & yr %in% 2017:2018)
  b <- lin(y, w, ar == "A" & yr %in% 2018:2019)
  expect_identical(c(k$a, k$b), c("2017-2018", "2018-2019"))
  expect_equal(k$diff, 1000 * (a$r - b$r), tolerance = 1e-13)
  expect_equal(k$se, 1000 * sqrt(tsl(a$z - b$z, p$V2117, p$V2118)),
               tolerance = 1e-12)
  # without the covariance the standard error would differ
  ind <- 1000 * sqrt(tsl(a$z, p$V2117, p$V2118) +
                       tsl(b$z, p$V2117, p$V2118))
  expect_false(isTRUE(all.equal(k$se, ind)))
  # totals over periods of 2 and 1 years: each its annual average
  t <- ncvst(f$inc, p, "AREA", est = "total", pool = list(2017:2018, 2019),
             test = TRUE)$cmp
  k <- t[t$ga == "B" & t$a != t$b, ]
  za <- ifelse(ar == "B" & yr %in% 2017:2018, y / 2, 0)
  zb <- ifelse(ar == "B" & yr == 2019, y, 0)
  expect_equal(k$diff, sum(za) - sum(zb), tolerance = 1e-13)
  expect_equal(k$se, sqrt(tsl(za - zb, p$V2117, p$V2118)), tolerance = 1e-12)
  # a percentage of an area without a victimisation of the type: NaN
  q <- ncvst(f$inc, p, "AREA", type = 2, est = "pc", chr = "V4399",
             test = TRUE)$cmp
  expect_true(all(is.nan(q$diff)))
  expect_null(ncvst(f$inc, p, "AREA")$cmp)
})

test_that("ncvst() refuses what it cannot evaluate", {
  f <- stx()
  expect_error(ncvst(f$inc, f$pop), "`by` must name the area column")
  expect_error(ncvst(f$inc, f$pop, "ZONE"), "`pop` has no column ZONE")
  expect_error(ncvst(f$inc, f$pop, "AREA", est = "pc"),
               "`chr` is needed for est = \"pc\"")
  expect_error(ncvst(f$inc, f$pop, "AREA", cvmax = 0),
               "`cvmax` must be positive")
  expect_error(ncvst(f$inc, f$pop, "AREA", nmin = -1),
               "`nmin` must be at least 0")
  expect_error(ncvst(f$inc, f$pop, "AREA", rrmin = 101),
               "`rrmin` must be between 0 and 100")
  expect_error(ncvst(f$inc, f$pop, "AREA", cov = data.frame(area = "A")),
               "`cov` has no column sub, wt, ctl")
  expect_error(ncvst(f$inc, f$pop, "AREA", cov = data.frame(
    area = "A", sub = "s", wt = 1, ctl = 0)), "`cov\\$ctl` must be positive")
  expect_error(ncvst(f$inc, f$pop, "AREA", rsp = data.frame(
    area = "A", var = "v", lvl = "l", elig = 5, resp = 6)),
    "`rsp\\$resp` must not exceed `rsp\\$elig`")
  expect_error(ncvst(f$inc, f$pop, "AREA", pool = 2016),
               "no interview of positive weight in 2016")
  expect_error(ncvst(f$inc, f$pop, "AREA", est = "prev"),
               "`est` must be one of")
})

test_that("ncvplt() draws the areas of ncvst() over the periods", {
  f <- stx()
  r <- ncvst(f$inc, f$pop, "AREA", pool = list(2017:2018, 2018:2019))
  # area C's interval is a point up to rounding (a standard error of
  # 1e-14), which arrows() warns about: A and B only
  r$est <- r$est[r$est$group != "C", ]
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  d <- ncvplt(r)
  expect_identical(d$series, r$est$group)
  expect_identical(d$flag, r$est$flag)
  expect_identical(d$y, r$est$rate)
})
