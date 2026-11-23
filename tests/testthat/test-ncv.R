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
