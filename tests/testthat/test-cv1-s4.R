# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# format.sctidy(), fdrep(), kalfl(), erltr(), fepnl(), olsdx(), enfal(),
# ediv(), vodtst(), cmprk(), cjpost(), ppmlcf(family = "nb"), bdq(),
# predict.bartfx() and advdif2d(): checks, branches and print arms not
# reached elsewhere

test_that("format.sctidy() counts the rows past ten; no interval at all", {
  x <- structure(data.frame(REF_DATE = 1:12, VALUE = 1:12, quality = "A"),
                 class = c("sctidy", "data.frame"))
  expect_true("(2 more rows)" %in% format(x))
  expect_identical(.ignull(c("a", "b"), c(NA, NA), c(NA, NA), 0, "up",
                           "down"),
                   "No row has an interval to judge it by.")
})

test_that("fdrep() refuses an empty frame; a column with nothing seen", {
  expect_error(fdrep(data.frame(), 1),
               "`x` must be a vector, a matrix or a data frame with rows",
               fixed = TRUE)
  expect_identical(.fdone(c(NA, NA), factor(c("a", "b")), 1), c(NA, NA))
})

test_that("kalfl() approximate start on a varying and a constant series", {
  k <- kalfl(c(1, 2, 3, 2, 4, 5, 4, 6), init = "approx")
  expect_true(k$ml)
  # constant y and given variances: the start variance falls back to 1e6
  k <- kalfl(rep(3, 8), var = c(1, 1), init = "approx")
  expect_false(k$ml)
  expect_true(all(is.finite(k$fc[[2L]])))
  expect_identical(.ebbynm(c(a = 1, z = 5, b = 2), c("a", "z", "b"), "w",
                           c("a", "b"), "f"), c(1, 2))
})

test_that("erltr() starts from an empty period; a day with no arrivals", {
  e <- erltr(c(0, 2, 3), 1, 3)
  expect_identical(e$tab$pst[1L], 0)
  e <- erltr(c(0, 0), 1, 1)
  expect_identical(e$pdavg, 0)
  expect_output(print(e), "arrival-weighted 0", fixed = TRUE)
})

test_that("plot.fepnl() with and without slopes; print.olsdx() for both", {
  set.seed(2)
  d <- expand.grid(year = 2016:2023, prov = paste0("p", 1:30))
  d$cper <- runif(240, 0.005, 0.04)
  d$ur <- runif(240, 0.01, 0.03)
  d$eipa <- rnorm(240, 5)
  d$cases <- 50 + 9000 * d$cper + 1500 * d$ur - 4e5 * d$cper * d$ur +
    rnorm(240, sd = 5)
  x <- d[c("cper", "eipa", "ur")]
  r <- fepnl(d$cases, x, d$prov, d$year, int = c("cper", "ur"))
  r0 <- fepnl(d$cases, x, d$prov, d$year)
  expect_false(is.null(r$slopes))
  expect_null(r0$slopes)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  # an interval of zero length is drawn as a segment, with no warning
  expect_no_warning(plot(r))
  expect_no_error(plot(r0))
  set.seed(4)
  w <- data.frame(temp = rnorm(84, 26, 8), hum = runif(84, 10, 60),
                  haze = rpois(84, 15))
  y <- 5 + 0.7 * w$temp + 0.15 * w$hum + 0.35 * w$haze + rnorm(84, sd = 4)
  at <- c(temp = 35, hum = 74, haze = 25)
  expect_output(print(olsdx(y, w, at = at, pred = "new")), "new rows at")
  expect_output(print(olsdx(y, w, at = at)), "means at")
})

test_that("enfal() refuses a zero total and a wrong number of minima", {
  expect_error(enfal(c(0, 0), 3), "`w` must have a positive total",
               fixed = TRUE)
  expect_error(enfal(c(1, 2, 3), 6, min = c(1, 1)),
               "`min` must be one number or one per site, 3", fixed = TRUE)
})

test_that("plot.ediv() for a matrix and for a series without changes", {
  set.seed(1)
  y <- c(rnorm(60), rnorm(60, 3))
  e <- ediv(cbind(y, y), minseg = 20, nperm = 19)
  expect_identical(e$cpts, 60L)
  # 19 permutations cannot give p below 0.05: no change at sig 0.001
  e0 <- ediv(rnorm(60), sig = 0.001, nperm = 19, minseg = 20)
  expect_identical(e0$cpts, integer(0))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(plot(e))
  expect_no_error(plot(e0))
})

test_that("vodtst() reads the counts of a frame and of a matrix", {
  st <- data.frame(day = c(600, 400), night = c(700, 300),
                   row.names = c("white", "black"))
  r <- vodtst(st, level = 0.9)
  expect_equal(r$ratio, c(1, 1.4 * 7 / 6.3), tolerance = 1e-12)
  expect_identical(vodtst(as.matrix(st), level = 0.9), r)
})

test_that("prints of cmprk(), cjpost() and bdq() with their options", {
  set.seed(1)
  r <- cmprk(rexp(40), sample(0:2, 40, TRUE), grp = rep(1:2, 20))
  expect_output(print(r), "Gray's test between groups:", fixed = TRUE)
  expect_output(print(cjpost(9, 1, "pois", a = 16, b = 4)),
                "Gamma posterior: a = 25, b = 5", fixed = TRUE)
  p <- cjpost(3, 50, thr = 0.03)
  expect_output(print(p), "Beta posterior: a = 4, b = 48", fixed = TRUE)
  expect_output(print(p), "pthr", fixed = TRUE)
  expect_output(print(bdq(1, 1 / 6, c = 3, k = 7, ks = 2, mu0 = 0.1)),
                "rate 0.1 below 2 present", fixed = TRUE)
})

test_that("ppmlcf(family = \"nb\"): naive errors under each correction", {
  set.seed(62)
  n <- 240
  d <- data.frame(city = rep(1:80, 3), yr = rep(1:3, each = 80))
  u <- rnorm(80)[d$city]
  d$dist <- runif(80, 0, 5)[d$city]
  d$lead <- 1.5 - 0.3 * d$dist + 0.5 * u + rnorm(n, 0, 0.3)
  d$hom <- stats::rnbinom(n, size = 3, mu = exp(1 + 0.4 * d$lead + 0.3 * u))
  se <- vapply(c("G", "nk", "none"), function(s) {
    ppmlcf(d, "hom", "lead", "dist", fe = "yr", clus = "city",
           family = "nb", se = "naive", ssc = s)$coef$se
  }, numeric(2L))
  # G / (G - 1) = 80 / 79 between none and G
  expect_equal(se[, "G"]^2 / se[, "none"]^2, rep(80 / 79, 2),
               tolerance = 1e-10)
  expect_true(all(se[, "nk"] > se[, "G"]))
})

test_that("predict.bartfx() of a multinomial fit: kept data and draws", {
  set.seed(1)
  x <- matrix(rnorm(300), 100)
  y <- sample(c("a", "b", "c"), 100, TRUE)
  f <- bartfx(x, y, fam = "multinom", ntree = 5, ndpost = 20, nskip = 5)
  expect_error(predict(f, x[1:2, ]),
               "the data were not kept: fit it with `keep = TRUE`",
               fixed = TRUE)
  g <- bartfx(x, y, fam = "multinom", ntree = 5, ndpost = 20, nskip = 5,
              keep = TRUE)
  p <- predict(g, x[1:2, ], draws = TRUE)
  expect_named(p, c("a", "b", "c"))
  expect_equal(p$a + p$b + p$c, matrix(1, 20, 2), tolerance = 1e-12)
})

test_that("advdif2d(): sub-steps for an unstable dt, both prints", {
  c0 <- matrix(0, 7, 6)
  c0[3, 3] <- 1
  a <- advdif2d(c0, 0.7, -0.4, 0.2, 0.1, 1, 1, 0.5, 6)
  expect_output(print(a), "(within the bound of 1)", fixed = TRUE)
  expect_warning(a <- advdif2d(c0, 2, 1, 0.5, 0.5, 1, 1, 1, 3),
                 "stability bound")
  expect_identical(a$substeps, 5L)
  expect_identical(.adwork(10, 10, 5, 2.5, 1e6, "f"), 3L)
  expect_identical(.adwork(10, 10, 5, 0.5, 1e6, "f"), 1L)
})
