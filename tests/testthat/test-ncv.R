# ncvjn() and ncvrt() (R/ncv.R). The expected values are the formulas of
# the BJS guide to direct variance estimation (Shook-Sa, Couzens and
# Berzofsky 2015) written out by hand; the variance is svymx()'s.

files <- function() {
  hh <- data.frame(IDHH = c("h1", "h2"), YEARQ = 2022.1,
                   WGTHHCY = c(1500, 1700))
  per <- data.frame(IDHH = c("h1", "h1", "h2"), IDPER = c("p1", "p2", "p3"),
                    YEARQ = 2022.1, WGTPERCY = c(1400, 1600, 1800))
  inc <- data.frame(
    IDHH = c("h1", "h1", "h2", "h9"), IDPER = c("p1", "p1", "p3", "p9"),
    YEARQ = c("2022.1", "2022.1", "2022.1", "2022.1"),
    WGTVICCY = c(2800, 2800, 3600, 100), V4016 = c(1, 12, 998, 1),
    V4017 = c("(1) 1-5 incidents", "(2) 6 or more", "(2) 6 or more",
              "(1) 1-5 incidents"),
    V4018 = c(NA, "(1) Similar", "(1) Similar", NA),
    V4019 = c(NA, "(2) No (is a series)", "(2) No (is a series)", NA),
    V4529 = c(17, 20, 56, 1), SERIES_IWEIGHT = c(1400, 14000, 3600, 1)
  )
  list(hh = hh, per = per, inc = inc)
}

test_that("ncvjn() attaches the weights and the series count", {
  f <- files()
  j <- ncvjn(f$inc, f$per, f$hh)
  # a series of 12 counts 10 (the cap); one of an unknown number, 6
  expect_identical(j[["nser"]], c(1, 10, 6, 1))
  expect_identical(j[["wser"]], c(2800, 28000, 21600, 100))
  expect_identical(j[["wvic"]], j[["WGTVICCY"]])
  expect_identical(j[["winc"]], f$inc$SERIES_IWEIGHT)
  expect_identical(j[["wper"]], c(1400, 1400, 1800, NA))
  expect_identical(j[["whh"]], c(1500, 1500, 1700, NA))
  expect_identical(attr(j, "unmatched"), c(per = 1L, hh = 1L))
  expect_identical(ncvjn(f$inc, cap = 6)[["nser"]], c(1, 6, 6, 1))
  expect_identical(attr(ncvjn(f$inc), "unmatched"),
                   c(per = NA_integer_, hh = NA_integer_))
})

test_that("ncvjn() sums the victimisations of a person or household", {
  f <- files()
  p <- ncvjn(f$inc, f$per, f$hh, unit = "person")
  expect_identical(p[["nvic"]], c(11, 0, 6))
  expect_identical(p[["vwt"]], c(30800, 0, 21600))
  expect_identical(p[["whh"]], c(1500, 1500, 1700))
  expect_identical(p[["year"]], c(2022, 2022, 2022))
  expect_identical(attr(p, "unmatched"), c(inc = 1L, hh = 0L))
  h <- ncvjn(f$inc, hh = f$hh, unit = "household")
  expect_identical(h[["nvic"]], c(11, 6))
  expect_identical(attr(h, "unmatched"), c(inc = 1L))
})

test_that("ncvjn() refuses what it cannot join", {
  f <- files()
  expect_error(ncvjn(f$inc, unit = "person"),
               "`per` is needed for unit \"person\"")
  expect_error(ncvjn(f$inc, unit = "household"),
               "`hh` is needed for unit \"household\"")
  expect_error(ncvjn(f$inc[-4L]), "`inc` has no column WGTVICCY")
  expect_error(ncvjn(f$inc, per = 1), "`per` must be a data frame")
  expect_error(ncvjn(f$inc, cap = 5), "`cap` must be at least 6")
  expect_error(ncvjn(f$inc, unit = "street"), "`unit` must be one of")
})

# A survey of 2 years, 4 strata of 2 first-stage units, 6 people each.
survey <- function() {
  n <- 96
  i <- seq_len(n)
  pop <- data.frame(
    IDPER = sprintf("p%02d", (i - 1) %% 48 + 1), IDHH = sprintf("h%02d", i),
    YEARQ = rep(c(2021.1, 2022.2), each = 48),
    WGTPERCY = 1000 + 10 * ((i * 7) %% 13), WGTHHCY = 2000 + i,
    V2117 = rep(rep(1:4, each = 12), 2), V2118 = rep(rep(1:2, each = 6), 8),
    V3018 = rep(c("(1) Male", "(2) Female"), 48)
  )
  pop$WGTPERCY[[3L]] <- 0
  v <- c(1, 5, 9, 14, 20, 27, 33, 40, 49, 50, 58, 66, 77, 90, 3)
  inc <- data.frame(
    IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = pop$YEARQ[v],
    WGTVICCY = 2 * pop$WGTPERCY[v] + 1, V4016 = c(rep(1, 14), 1),
    V4017 = 1, V4018 = NA, V4019 = NA,
    V4529 = c(17, 11, 5, 20, 1, 56, 31, 17, 17, 14, 40, 20, 13, 12, 17),
    V4022 = c(3, 3, 3, 1, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3)
  )
  inc$V4016[[2L]] <- 12
  inc$V4017[[2L]] <- 2
  inc$V4019[[2L]] <- 2
  list(pop = pop, inc = inc)
}

# The rate and its design-based standard error of one year, by hand.
byhand <- function(s, t, codes, abroad = FALSE, dom = NULL) {
  pop <- s$pop[s$pop$WGTPERCY > 0, ]
  inc <- s$inc[s$inc$V4529 %in% codes & (abroad | s$inc$V4022 != 1), ]
  ser <- ifelse(inc$V4017 == 2, pmin(inc$V4016, 10), 1)
  key <- paste(pop$IDPER, pop$YEARQ)
  vw <- vapply(key, function(k) {
    sum((inc$WGTVICCY * ser)[paste(inc$IDPER, inc$YEARQ) == k])
  }, 0)
  u <- floor(pop$YEARQ) == t
  y <- vw[u] / pop$WGTPERCY[u]
  r <- svymx(unname(y), pop$WGTPERCY[u], as.character(pop$V2117[u]),
             as.character(pop$V2118[u]), by = dom[u])
  list(rate = 1000 * r$est$est, se = 1000 * r$est$se,
       num = 1000 * sum(vw[u]) / sum(pop$WGTPERCY[u]))
}

test_that("ncvrt() gives the rate of BJS and svymx()'s standard error", {
  s <- survey()
  r <- ncvrt(s$inc, s$pop, "violent")
  expect_named(r, c("year", "rate", "se", "lo", "hi", "cv", "nvic", "n",
                    "df", "flag"))
  expect_identical(r[["year"]], c(2021, 2022))
  for (t in 1:2) {
    h <- byhand(s, 2020 + t, 1:20)
    expect_equal(r[["rate"]][[t]], h$num, tolerance = 1e-13)
    expect_equal(r[["rate"]][[t]], h$rate, tolerance = 1e-15)
    expect_equal(r[["se"]][[t]], h$se, tolerance = 1e-15)
  }
  # 2021: incidents 1, 5, 9, 14, 20, 27, 33, 40 less the property ones
  # (27, 33) and the one abroad (14), the series of 12 counting 10; 2022:
  # 49, 50, 66, 77, 90; incident 3 has an interview of weight 0
  expect_identical(r[["nvic"]], c(14, 5))
  expect_identical(r[["n"]], c(47, 48))
  expect_identical(r[["flag"]], r[["cv"]] > 30 | r[["nvic"]] <= 10)
  expect_identical(attr(r, "unmatched"), 1L)
  a <- ncvrt(s$inc, s$pop, "violent", abroad = TRUE, year = 2021)
  expect_equal(a[["rate"]], byhand(s, 2021, 1:20, TRUE)$rate,
               tolerance = 1e-15)
  g <- ncvrt(s$inc, s$pop, "violent", by = "V3018", year = 2022)
  h <- byhand(s, 2022, 1:20, dom = s$pop$V3018[s$pop$WGTPERCY > 0])
  expect_identical(g[["group"]], c("(1) Male", "(2) Female"))
  expect_equal(g[["rate"]], h$rate, tolerance = 1e-15)
  expect_equal(g[["se"]], h$se, tolerance = 1e-15)
  expect_identical(sum(g[["nvic"]]), 5)
})

test_that("ncvrt() takes the types of crime of BJS or codes", {
  s <- survey()
  r <- ncvrt(s$inc, s$pop, "smpasl", year = 2022)
  expect_equal(r[["rate"]], byhand(s, 2022, c(14, 17, 20))$rate,
               tolerance = 1e-15)
  expect_identical(ncvrt(s$inc, s$pop, c(17, 20), year = 2022)[["nvic"]], 2)
  expect_identical(ncvrt(s$inc, s$pop, "rob", year = 2021)[["nvic"]], 1)
  p <- ncvrt(s$inc, s$pop, "property")
  # households: every household of positive weight, by WGTHHCY
  expect_identical(p[["n"]], c(48, 48))
  expect_identical(p[["nvic"]], c(2, 1))
  s$pop$V3018[[2L]] <- NA
  m <- ncvrt(s$inc, s$pop, "violent", by = "V3018", year = 2021)
  expect_true("(missing)" %in% m[["group"]])
})

test_that("ncvrt() refuses what it cannot estimate", {
  s <- survey()
  expect_error(ncvrt(s$inc, s$pop, "arson"),
               "`type` must be one of \"violent\", \"rsa\"")
  expect_error(ncvrt(s$inc, s$pop, c(1, 31)),
               "`type` mixes personal (1 to 23) and property codes",
               fixed = TRUE)
  expect_error(ncvrt(s$inc, s$pop, 0), "`type` must be at least 1")
  expect_error(ncvrt(s$inc, s$pop[-4L], "violent"),
               "`pop` has no column WGTPERCY")
  expect_error(ncvrt(s$inc[-10L], s$pop), "`inc` has no column V4022")
  expect_error(ncvrt(s$inc, s$pop, by = 2), "`by` must be one piece")
  expect_error(ncvrt(s$inc, s$pop, by = "age"), "`pop` has no column age")
  expect_error(ncvrt(s$inc, s$pop, year = 1999),
               "no interview of positive weight in 1999")
  expect_error(ncvrt(s$inc, s$pop, abroad = 1), "`abroad` must be TRUE")
  expect_error(ncvrt(s$inc, s$pop, level = 2), "^ncvrt: ")
})

# A design of 2 strata of 2 first-stage units, 2 people each, in each of
# the years given, every year the same units: weights and victimisations
# by hand.
tiny <- function(years = 2010) {
  k <- length(years)
  pop <- data.frame(
    IDPER = sprintf("p%d", seq_len(8 * k)),
    IDHH = sprintf("h%d", seq_len(8 * k)),
    YEARQ = rep(years + 0.1, each = 8),
    WGTPERCY = c(100, 200, 150, 250, 120, 180, 300, 50) *
      rep(seq_len(k), each = 8),
    WGTHHCY = 500,
    V2117 = rep(c(1, 1, 1, 1, 2, 2, 2, 2), k),
    V2118 = rep(c(1, 1, 2, 2, 1, 1, 2, 2), k),
    V3018 = rep(c("m", "f"), 4 * k)
  )
  v <- c(1, 4, 5, 7)
  inc <- data.frame(
    IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = pop$YEARQ[v],
    WGTVICCY = c(200, 500, 240, 600), V4016 = c(1, 7, 1, 1),
    V4017 = c(1, 2, 1, 1), V4018 = NA, V4019 = c(NA, 2, NA, NA),
    V4529 = c(17, 11, 5, 56), V4022 = 3, V4399 = c(1, 2, 1, 1)
  )
  for (j in seq_len(k)[-1L]) {
    u <- inc[1:3, ]
    u$IDPER <- pop$IDPER[v[1:3] + 8 * (j - 1)]
    u$IDHH <- pop$IDHH[v[1:3] + 8 * (j - 1)]
    u$YEARQ <- years[[j]] + 0.1
    u$WGTVICCY <- u$WGTVICCY * (j + 1)
    inc <- rbind(inc, u)
  }
  list(pop = pop, inc = inc)
}

# The Taylor variance of the total of z with replacement of first-stage
# units, by the formula of Williams et al. (2015, section 2.2.2).
tslv <- function(z, st, ps) {
  v <- 0
  for (h in unique(st)) {
    zh <- tapply(z[st == h], ps[st == h], sum)
    v <- v + length(zh) / (length(zh) - 1) * sum((zh - mean(zh))^2)
  }
  v
}

test_that("ncvrt() gives the Taylor variance of the guide, by hand", {
  s <- tiny()
  # violent: p1 200, p4 500 x a series of 7, p5 240; p7's theft is not
  y <- c(200, 0, 0, 3500, 240, 0, 0, 0)
  w <- s$pop$WGTPERCY
  st <- s$pop$V2117
  ps <- s$pop$V2118
  r <- ncvrt(s$inc, s$pop, "violent")
  rr <- sum(y) / sum(w)
  z <- (y - rr * w) / sum(w)
  expect_equal(r$rate, 1000 * rr, tolerance = 1e-15)
  expect_equal(r$se, 1000 * sqrt(tslv(z, st, ps)), tolerance = 1e-14)
  expect_identical(r$nvic, 9)
  expect_identical(r$df, 2)
  t <- ncvrt(s$inc, s$pop, "violent", est = "total")
  expect_named(t, c("year", "total", "se", "lo", "hi", "cv", "nvic", "n",
                    "df", "flag"))
  expect_equal(t$total, sum(y), tolerance = 1e-15)
  expect_equal(t$se, sqrt(tslv(y, st, ps)), tolerance = 1e-14)
  expect_equal(t$cv, 100 * t$se / t$total, tolerance = 1e-14)
  expect_true(t$flag)
})

test_that("ncvrt() gives the log interval by default, and Wald's", {
  s <- tiny()
  r <- ncvrt(s$inc, s$pop, "violent", level = 0.9)
  q <- qt(0.95, r$df)
  expect_equal(r$lo, r$rate * exp(-q * r$se / r$rate), tolerance = 1e-15)
  expect_equal(r$hi, r$rate * exp(q * r$se / r$rate), tolerance = 1e-15)
  w <- ncvrt(s$inc, s$pop, "violent", level = 0.9, ci = "wald")
  expect_equal(w$lo, r$rate - q * r$se, tolerance = 1e-15)
  expect_equal(w$hi, r$rate + q * r$se, tolerance = 1e-15)
  expect_lt(w$lo, 0)
  expect_gt(r$lo, 0)
  # no victimisation of the type: a rate of 0 with an interval at 0
  z <- ncvrt(s$inc, s$pop, "rsa")
  expect_identical(c(z$rate, z$se, z$lo, z$hi), c(0, 0, 0, 0))
  expect_identical(z$cv, NA_real_)
  expect_true(z$flag)
})

test_that("ncvrt() flags by cvmax and the count with series", {
  s <- tiny()
  r <- ncvrt(s$inc, s$pop, "violent")
  expect_identical(ncvrt(s$inc, s$pop, "violent", cvmax = 50)$flag, TRUE)
  b <- s$inc[rep(1:3, 4), ]
  b$IDPER <- s$pop$IDPER[rep(c(1, 4, 5), 4)]
  b$V4016 <- 1
  b$V4017 <- 1
  b$V4019 <- NA
  f <- ncvrt(b, s$pop, "violent", cvmax = 1000)
  expect_identical(f$nvic, 12)
  expect_false(f$flag)
  expect_true(ncvrt(b, s$pop, "violent", cvmax = f$cv - 1e-9)$flag)
  expect_false(ncvrt(b, s$pop, "violent", cvmax = f$cv)$flag)
  expect_error(ncvrt(s$inc, s$pop, cvmax = 0), "`cvmax` must be positive")
  expect_identical(r$flag, TRUE)
})

test_that("pooled years share their units within a Year Group", {
  s <- tiny(c(2004, 2005))
  st <- s$pop$V2117
  ps <- s$pop$V2118
  y <- c(200, 0, 0, 3500, 240, 0, 0, 0, 600, 0, 0, 1500 * 7, 720, 0, 0, 0)
  w <- s$pop$WGTPERCY
  p <- ncvrt(s$inc, s$pop, "violent", pool = 2004:2005)
  expect_named(p, c("pool", "rate", "se", "lo", "hi", "cv", "nvic", "n",
                    "df", "flag"))
  expect_identical(p$pool, "2004-2005")
  rr <- sum(y) / sum(w)
  expect_equal(p$rate, 1000 * rr, tolerance = 1e-15)
  # the same first-stage units in both years: their totals add
  z <- (y - rr * w) / sum(w)
  expect_equal(p$se, 1000 * sqrt(tslv(z, st, ps)), tolerance = 1e-14)
  expect_identical(p$df, 2)
  expect_identical(p$nvic, 18)
  # 2005 and 2006 are in different groups: independent
  s2 <- tiny(c(2005, 2006))
  y2 <- y
  t <- ncvrt(s2$inc, s2$pop, "violent", est = "total", pool = 2005:2006)
  g <- paste(c(rep(2, 8), rep(3, 8)), st)
  expect_equal(t$se, sqrt(tslv(y2, g, ps)), tolerance = 1e-14)
  one <- ncvrt(s2$inc, s2$pop, "violent", est = "total")
  expect_equal(t$se^2, sum(one$se^2), tolerance = 1e-14)
  expect_identical(t$df, 4)
  # named pools, several at once
  l <- ncvrt(s$inc, s$pop, "violent", pool = list(a = 2004, b = 2004:2005))
  expect_identical(l$pool, c("a", "b"))
  expect_equal(l$rate[[1L]], ncvrt(s$inc, s$pop, year = 2004)$rate,
               tolerance = 1e-15)
  expect_identical(ncvrt(s$inc, s$pop, pool = list(c(2004, 2006)))$pool,
                   "2004+2006")
})

test_that("pooled years outside the Year Groups are refused", {
  s <- tiny(c(2015, 2016))
  expect_error(ncvrt(s$inc, s$pop, pool = 2015:2016),
               "year 2016 is in no Year Group of `ygrp` (1993 to 2015)",
               fixed = TRUE)
  g <- ncvrt(s$inc, s$pop, pool = 2015:2016,
             ygrp = c(1993, 1997, 2006, 2016, 2026))
  one <- ncvrt(s$inc, s$pop, est = "total")
  gt <- ncvrt(s$inc, s$pop, est = "total", pool = 2015:2016,
              ygrp = c(1993, 1997, 2006, 2016, 2026))
  expect_equal(gt$se^2, sum(one$se^2), tolerance = 1e-14)
  expect_identical(nrow(g), 1L)
  # a single year needs no Year Group
  expect_identical(nrow(ncvrt(s$inc, s$pop, year = 2016)), 1L)
  expect_error(ncvrt(s$inc, s$pop, year = 2015, pool = 2015),
               "`year` and `pool` cannot both be given")
  expect_error(ncvrt(s$inc, s$pop, pool = 2015:2016, ygrp = 2000),
               "`ygrp` must be two or more increasing years")
  expect_error(ncvrt(s$inc, s$pop, pool = 1990:1991),
               "no interview of positive weight in 1990-1991")
})

test_that("BRR gives Taylor's variance of a total, and by hand", {
  s <- tiny()
  y <- c(200, 0, 0, 3500, 240, 0, 0, 0)
  w <- s$pop$WGTPERCY
  t0 <- ncvrt(s$inc, s$pop, "violent", est = "total")
  for (k in c(0, 0.3, 0.5)) {
    b <- ncvrt(s$inc, s$pop, "violent", est = "total", var = "brr", fay = k)
    expect_equal(b$se, t0$se, tolerance = 1e-14)
    expect_identical(b$total, t0$total)
  }
  # two strata: half-samples of Sylvester's matrix of order 4, columns 2
  # and 3: (+, +), (-, +), (+, -), (-, -); + takes the first unit
  a <- rbind(c(1, 1), c(-1, 1), c(1, -1), c(-1, -1))
  psu <- (s$pop$V2117 - 1) * 2 + s$pop$V2118
  k <- 0.5
  rate <- function(f) sum(f[psu] * y) / sum(f[psu] * w)
  fk <- function(x) if (x > 0) c(2 - k, k) else c(k, 2 - k)
  rg <- apply(a, 1L, function(r) rate(c(fk(r[[1L]]), fk(r[[2L]]))))
  b <- ncvrt(s$inc, s$pop, "violent", var = "brr", fay = k)
  expect_equal(b$se, 1000 * sqrt(sum((rg - sum(y) / sum(w))^2) /
                                   (4 * (1 - k)^2)), tolerance = 1e-14)
  expect_equal(b$cv, 100 * b$se / b$rate, tolerance = 1e-14)
  r <- ncvrt(s$inc, s$pop, "violent")
  expect_equal(b$se, r$se, tolerance = 0.2)
  expect_error(ncvrt(s$inc, s$pop, var = "brr", fay = 1),
               "`fay` must be below 1")
  p3 <- s$pop
  p3$V2118[[2L]] <- 3
  expect_error(ncvrt(s$inc, p3, var = "brr"),
               paste("`var = \"brr\"` needs two first-stage units in every",
                     "stratum: stratum 1 has 3"), fixed = TRUE)
})

test_that("a stratum of one first-stage unit is refused", {
  s <- tiny()
  s$pop$V2118[s$pop$V2117 == 2] <- 1
  expect_error(ncvrt(s$inc, s$pop), "^ncvrt: a stratum has one first-stage")
})

test_that("ncvpc() gives the guide's percentage, by hand", {
  s <- tiny()
  # violent: p1 200 (reported), p4 3500 (not), p5 240 (reported)
  a <- c(200, 0, 0, 0, 240, 0, 0, 0)
  y <- c(200, 0, 0, 3500, 240, 0, 0, 0)
  st <- s$pop$V2117
  ps <- s$pop$V2118
  p <- ncvpc(s$inc, s$pop, "V4399", 1)
  expect_named(p, c("year", "pc", "se", "lo", "hi", "cv", "rse", "nvic",
                    "df", "flag"))
  pp <- sum(a) / sum(y)
  z <- (a - pp * y) / sum(y)
  se <- 100 * sqrt(tslv(z, st, ps))
  expect_equal(p$pc, 100 * pp, tolerance = 1e-14)
  expect_equal(p$se, se, tolerance = 1e-13)
  # the logit interval and the RSE of log(P) of Williams et al.
  q <- qt(0.975, 2)
  lz <- log(pp / (1 - pp))
  sz <- (se / 100) / (pp * (1 - pp))
  expect_equal(p$lo, 100 * exp(lz - q * sz) / (1 + exp(lz - q * sz)),
               tolerance = 1e-13)
  expect_equal(p$hi, 100 * exp(lz + q * sz) / (1 + exp(lz + q * sz)),
               tolerance = 1e-13)
  expect_equal(p$rse, 100 * se / (100 * pp * abs(log(pp))), tolerance = 1e-13)
  expect_identical(p$nvic, 9)
  expect_true(p$flag)
  # above 50: the RSE of log(100 - P)
  n <- ncvpc(s$inc, s$pop, "V4399", 2)
  expect_equal(n$pc, 100 - p$pc, tolerance = 1e-14)
  expect_equal(n$rse, 100 * n$se / ((100 - n$pc) * abs(log(1 - n$pc / 100))),
               tolerance = 1e-14)
})

test_that("ncvpc() gives points at 0 and 100 and NaN without cases", {
  s <- tiny()
  z <- ncvpc(s$inc, s$pop, "V4399", 9)
  expect_identical(c(z$pc, z$se, z$lo, z$hi), c(0, 0, 0, 0))
  expect_identical(z$rse, NaN)
  expect_true(z$flag)
  h <- ncvpc(s$inc, s$pop, "V4399", 1:2)
  expect_identical(c(h$pc, h$lo, h$hi), c(100, 100, 100))
  expect_true(h$flag)
  # by sex: robbery (p5, a man) in one group only; the other group has
  # no percentage, a row of NaN
  g <- ncvpc(s$inc, s$pop, "V4399", 1, by = "V3018")
  expect_identical(g$group, c("f", "m"))
  e <- ncvpc(s$inc, s$pop, "V4399", 1, type = "robbery", by = "V3018")
  expect_identical(e$group, c("f", "m"))
  expect_identical(is.nan(e$pc), c(TRUE, FALSE))
  expect_identical(e$nvic, c(0, 1))
  expect_true(all(e$flag))
  expect_identical(e$pc[[2L]], 100)
  expect_error(ncvpc(s$inc, s$pop, "V9999"), "`inc` has no column V9999")
  expect_error(ncvpc(s$inc, s$pop, 1), "`chr` must be one piece of text")
})

test_that("ncvpc() by BRR is near Taylor's, NaN where a half-sample is empty", {
  s <- tiny()
  t <- ncvpc(s$inc, s$pop, "V4399", 1)
  b <- ncvpc(s$inc, s$pop, "V4399", 1, var = "brr", fay = 0.5)
  expect_equal(b$pc, t$pc)
  expect_equal(b$se, t$se, tolerance = 0.3)
  e <- ncvpc(s$inc, s$pop, "V4399", 1, type = "robbery", var = "brr")
  expect_identical(e$se, NaN)
})

test_that("ncvdf() takes the covariance of years of one Year Group", {
  s <- tiny(c(2004, 2005))
  st <- s$pop$V2117
  ps <- s$pop$V2118
  w <- s$pop$WGTPERCY
  y <- c(200, 0, 0, 3500, 240, 0, 0, 0, 600, 0, 0, 1500 * 7, 720, 0, 0, 0)
  d <- ncvdf(s$inc, s$pop, 2004, 2005)
  expect_named(d, c("a", "b", "ea", "sea", "eb", "seb", "diff", "se", "z",
                    "p"))
  i <- rep(1:2, each = 8)
  za <- ifelse(i == 1, (y - sum(y[i == 1]) / sum(w[i == 1]) * w) /
                 sum(w[i == 1]), 0)
  zb <- ifelse(i == 2, (y - sum(y[i == 2]) / sum(w[i == 2]) * w) /
                 sum(w[i == 2]), 0)
  se <- 1000 * sqrt(tslv(za - zb, st, ps))
  expect_equal(d$se, se, tolerance = 1e-13)
  expect_equal(d$diff, d$ea - d$eb, tolerance = 1e-13)
  expect_equal(d$z, abs(d$diff) / se, tolerance = 1e-13)
  expect_equal(d$p, 2 * pnorm(-d$z), tolerance = 1e-13)
  # not the independent variance: the years share their units
  expect_false(isTRUE(all.equal(d$se^2, d$sea^2 + d$seb^2)))
  r <- ncvrt(s$inc, s$pop)
  expect_equal(c(d$ea, d$eb), r$rate, tolerance = 1e-14)
  expect_equal(c(d$sea, d$seb), r$se, tolerance = 1e-14)
  # different groups: independent
  s2 <- tiny(c(2005, 2006))
  t <- ncvdf(s2$inc, s2$pop, 2005, 2006, est = "total")
  expect_equal(t$se^2, t$sea^2 + t$seb^2, tolerance = 1e-14)
})

test_that("ncvdf() compares two groups and every group", {
  s <- tiny(c(2004, 2005))
  g <- ncvdf(s$inc, s$pop, 2004, 2004, by = "V3018", grp = c("m", "f"))
  v <- svymx(c(200, 0, 0, 3500, 240, 0, 0, 0) / s$pop$WGTPERCY[1:8],
             s$pop$WGTPERCY[1:8], s$pop$V2117[1:8], s$pop$V2118[1:8],
             by = s$pop$V3018[1:8], ref = "f")
  expect_equal(g$diff, 1000 * v$cmp$diff, tolerance = 1e-14)
  expect_equal(g$se, 1000 * v$cmp$se, tolerance = 1e-14)
  a <- ncvdf(s$inc, s$pop, 2004, 2005, by = "V3018")
  expect_identical(a$ga, c("f", "m"))
  expect_identical(a$gb, c("f", "m"))
  expect_identical(ncvdf(s$inc, s$pop, 2004, 2005, by = "V3018",
                         grp = "m")$diff, a$diff[[2L]])
  expect_error(ncvdf(s$inc, s$pop, 2004, 2004),
               "`a` and `b` share years of the same group")
  expect_error(ncvdf(s$inc, s$pop, 2004, 2005, grp = "m"),
               "`grp` needs `by`")
  expect_error(ncvdf(s$inc, s$pop, 2004, 2005, by = "V3018",
                     grp = c("m", "f", "x")),
               "`grp` must be one or two groups")
  expect_error(ncvdf(s$inc, s$pop, 2004, 2005, by = "V3018", grp = "x"),
               "group x has no interview of positive weight in 2004")
  expect_error(ncvdf(s$inc, s$pop, 2004, 2016),
               "year 2016 is in no Year Group")
  expect_error(ncvdf(s$inc, s$pop, 2004.5, 2005), "`a` must be a whole")
})

test_that("ncvgvf() reproduces the examples of the GVF guide", {
  # example 1: total violent victimisations, 2012
  e1 <- ncvgvf(6842593, a = -0.00025343, b = 6439, c = 3.704)
  expect_equal(round(e1$se, 3), 313834.091)
  # example 2: 2011 against 2012, rho 0.11
  e2 <- ncvgvf(c(5812523, 6842593), a = c(-0.00060211, -0.00025343),
               b = c(2439, 6439), c = c(9.511, 3.704), test = TRUE,
               rho = 0.11)
  expect_equal(round(e2$sea, 3), 356534.327)
  expect_equal(round(e2$z, 3), 2.298)
  # example 3: household burglaries, 2010 to 2012 pooled, rho 0.14
  e3 <- ncvgvf(10554559, a = list(c(-0.00020353, -0.00028723, -0.00020722)),
               b = list(c(2450, 4182, 2345)), c = list(c(2.035, 2.809, 2.116)),
               rhoy = 0.14)
  expect_equal(signif(e3$a, 5), -0.000095649)
  expect_equal(round(e3$b, 2), 3690.54)
  expect_equal(round(e3$c, 8), 1.65199157)
  expect_equal(round(e3$se, 2), 291449.33)
  expect_equal(round(e3$se / 3, 2), 97149.78)
  # examples 5 and 6: property crimes by household income, 2012
  e5 <- ncvgvf(c(25.5, 51.5), 19751046, b = 2810, c = 2.057, est = "pc")
  expect_equal(round(e5$se, 3), c(0.752, 0.916))
  # example 7: violent victimisations reported to police, 2010 to 2012
  e7 <- ncvgvf(43.6, 6931634, b = list(c(1384, 2439, 6439)),
               c = list(c(13.696, 9.511, 3.704)), rhoy = 0.11, est = "pc")
  expect_equal(round(e7$b, 2), 4047.79)
  expect_equal(round(e7$c, 3), 6.129)
  expect_equal(round(e7$se, 2), 1.93)
  # example 8: males, the domain parameters
  e8 <- ncvgvf(41.5, 3770672, b = list(c(1960, 2309, 3893)),
               c = list(c(17.278, 12.916, 8.530)), rhoy = 0.11, est = "pc")
  expect_equal(round(e8$b, 3), 3219.456)
  expect_equal(round(e8$c, 3), 8.819)
  expect_equal(round(e8$se, 2), 2.53)
  # examples 9 and 10: simple and aggravated assault, 2012
  # (the guide adds the two terms rounded, 0.438 + 0.485 and 0.0931 +
  # 0.0503, and prints 0.961 and 0.378 where they are 0.9619 and 0.3786;
  # its z of 14.0 divides by the rounded 1.03, 13.9 unrounded)
  e9 <- ncvgvf(c(18.2, 3.80), 261996322, b = 6439, c = 3.704, est = "rate")
  expect_equal(round(e9$se, 2), c(0.96, 0.38))
  e10 <- ncvgvf(c(18.2, 3.80), 261996322, b = 6439, c = 3.704, est = "rate",
                test = TRUE)
  expect_equal(round(e10$z), 14)
  # examples 11 and 12: property crimes reported to police, 2010 to 2012
  e11 <- ncvgvf(50.9, 371844199, b = list(c(2450, 4182, 2345)),
                c = list(c(2.035, 2.809, 2.116)), rhoy = 0.47, est = "rate")
  expect_equal(round(e11$b), 5336)
  expect_equal(round(e11$c, 2), 2.39)
  expect_equal(round(e11$se, 2), 1.34)
  e12 <- ncvgvf(c(36.0, 53.1), c(68462070, 85397321),
                b = list(c(3297, 2981, 2810)), c = list(c(1.687, 3.852, 2.057)),
                rhoy = 0.47, est = "rate")
  expect_equal(round(e12$b), c(5402, 5402))
  expect_equal(round(e12$c, 2), c(2.61, 2.61))
  expect_equal(round(e12$se, 2), c(2.12, 2.42))
  z12 <- ncvgvf(c(36.0, 53.1), c(68462070, 85397321),
                b = list(c(3297, 2981, 2810)), c = list(c(1.687, 3.852, 2.057)),
                rhoy = 0.47, est = "rate", test = TRUE)
  # (5.31 in the guide, which divides by the rounded 3.22)
  expect_equal(round(z12$z, 1), 5.3)
})

test_that("ncvgvf() gives the bulletin's interval and the log one", {
  # a standard error of 1.52 around 23.3 (Criminal Victimization, 2024)
  b <- 1.52^2 / (23.3 * (1000 - 23.3))
  r <- ncvgvf(23.3, 1, b = b, c = 0, est = "rate", ci = "wald")
  expect_equal(r$se, 1.52, tolerance = 1e-15)
  expect_equal(r$lo, 23.3 - qnorm(0.975) * 1.52, tolerance = 1e-15)
  expect_equal(round(r$hi, 2), 26.28)
  l <- ncvgvf(23.3, 1, b = b, c = 0, est = "rate")
  expect_equal(l$lo, 23.3 * exp(-qnorm(0.975) * 1.52 / 23.3),
               tolerance = 1e-15)
  p <- ncvgvf(c(0, 100, 30), 1e6, b = 2810, c = 2.057, est = "pc")
  expect_identical(c(p$lo[1:2], p$hi[1:2]), c(0, 100, 0, 100))
  expect_identical(p$cv[[1L]], NA_real_)
  expect_identical(ncvgvf(4e9, a = -1, b = 1, c = 1)$se, NaN)
})

test_that("ncvgvf() refuses what it cannot compute", {
  expect_error(ncvgvf(1, b = 1), "`b` and `c` must be given")
  expect_error(ncvgvf(1, b = 1, c = 1, est = "pc"),
               "`n` is needed for est = \"pc\"")
  expect_error(ncvgvf(101, 10, b = 1, c = 1, est = "pc"),
               "`x` must be at most 100 for est = \"pc\"")
  expect_error(ncvgvf(1:3, b = 1:2, c = 1), "`b` must have one value per")
  expect_error(ncvgvf(1, b = list(1:2), c = list(1:3)),
               "`a`, `b` and `c` must give an estimate one number of years")
  expect_error(ncvgvf(1:3, b = 1, c = 1, test = TRUE),
               "`test = TRUE` compares two estimates")
  expect_error(ncvgvf(1, b = 1, c = 1, rhoy = 2), "`rhoy` must be between")
  expect_error(ncvgvf(1, b = 1, c = 1, level = 1),
               "`level` must be strictly between 0 and 1")
  expect_error(ncvgvf(-1, b = 1, c = 1), "`x` must be at least 0")
})

test_that("ncvplt() draws the trend and the comparison it returns", {
  s <- tiny(c(2004, 2005))
  r <- ncvrt(s$inc, s$pop, by = "V3018")
  k <- keeps(ncvplt(r))
  expect_false(k$visible)
  expect_true(k$par)
  expect_named(k$value, c("x", "series", "y", "lo", "hi", "flag"))
  expect_identical(k$value$y, r$rate)
  expect_identical(k$value$flag, r$flag)
  p <- drw(ncvplt(ncvpc(s$inc, s$pop, "V4399", 1, pool = list(2004:2005))))
  expect_identical(p$x, "2004-2005")
  b <- ncvrt(s$inc, s$pop, by = "V3018", var = "brr")
  c2 <- drw(ncvplt(r, b, type = "cmp"))
  expect_identical(c2$x, r$cv)
  expect_identical(c2$y, b$cv)
  d1 <- ncvdf(s$inc, s$pop, 2004, 2005)
  g1 <- ncvgvf(c(d1$ea, d1$eb), b = 3000, c = 3, test = TRUE)
  expect_identical(drw(ncvplt(g1, d1, type = "cmp"))$y, d1$p)
  expect_error(drw(ncvplt(r, type = "cmp")), "`y` is needed")
  expect_error(drw(ncvplt(r, r[1, ], type = "cmp")),
               "`y` must be a result with the rows of `x`")
  expect_error(drw(ncvplt(g1)), "`x` must be a result of ncvrt() or ncvpc()",
               fixed = TRUE)
  expect_error(drw(ncvplt(1, type = "cmp")), "`x` must be a result")
})
