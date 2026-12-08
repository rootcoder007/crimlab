# nigtst(), rsfac(), rndnum() and ssdup() (R/fat.R). The expected values
# are the published formulas written out by hand on small ledgers.

test_that("nigtst() gives the digit tests of a small ledger", {
  x <- c(10, 11, 11, 25, 99, 150, 0, NA, -5, 3, Inf)
  r <- nigtst(x)
  expect_named(r, c("conf", "sum", "last", "chisq", "dup", "n"))
  # 10, 11, 11, 25, 99 and 150 are used
  expect_identical(r[["n"]], 6L)
  # first digits 1 1 1 2 9 1
  e1 <- log10(1 + 1 / (1:9))
  p1 <- c(4, 1, 0, 0, 0, 0, 0, 0, 1) / 6
  # second digits 0 1 1 5 9 5
  e2 <- vapply(0:9, function(d) sum(log10(1 + 1 / (10 * (1:9) + d))), 0)
  p2 <- c(1, 2, 0, 0, 0, 2, 0, 0, 0, 1) / 6
  # first-two digits 10 11 11 25 99 15
  e12 <- log10(1 + 1 / (10:99))
  p12 <- tabulate(c(10, 11, 11, 25, 99, 15) - 9, 90) / 6
  expect_equal(
    r[["conf"]][["mad"]],
    c(mean(abs(p1 - e1)), mean(abs(p2 - e2)), mean(abs(p12 - e12))),
    tolerance = 1e-12
  )
  expect_identical(r[["conf"]][["test"]], c("first", "second", "firsttwo"))
  # the summation test: the sums of 10, 11 + 11, 150 (15), 25 and 99
  expect_identical(r[["sum"]][["digit"]], 10:99)
  s <- r[["sum"]]
  expect_identical(s[["sum"]][s[["digit"]] %in% c(10, 11, 15, 25, 99)],
                   c(10, 22, 150, 25, 99))
  expect_identical(sum(s[["n"]]), 6L)
  expect_equal(s[["share"]][s[["digit"]] == 15], 150 / 306,
               tolerance = 1e-12)
  expect_equal(s[["exp"]], rep(1 / 90, 90), tolerance = 1e-15)
  # last two digits 10 11 11 25 99 50: chi-square by hand, e = 0.06
  o <- tabulate(c(10, 11, 11, 25, 99, 50) + 1, 100)
  chi <- sum((o - 0.06)^2 / 0.06)
  expect_equal(chi, 95 * 0.06 + 4 * 0.94^2 / 0.06 + 1.94^2 / 0.06,
               tolerance = 1e-12)
  expect_equal(r[["chisq"]][["chisq"]], chi, tolerance = 1e-12)
  expect_identical(r[["chisq"]][["df"]], 99)
  expect_equal(r[["chisq"]][["p"]],
               pchisq(chi, 99, lower.tail = FALSE), tolerance = 1e-12)
  expect_identical(r[["last"]][["count"]], o)
  # the duplication test
  expect_identical(r[["dup"]][["amount"]], 11)
  expect_identical(r[["dup"]][["count"]], 2L)
  expect_equal(r[["dup"]][["share"]], 2 / 6, tolerance = 1e-15)
})

test_that("nigtst() labels the deviations by Nigrini's table", {
  set.seed(3)
  r <- nigtst(round(exp(runif(3000, log(10), log(1e6))), 2))
  cut <- list(c(0.006, 0.012, 0.015), c(0.008, 0.010, 0.012),
              c(0.0012, 0.0018, 0.0022))
  lab <- c("close", "acceptable", "marginal", "nonconformity")
  want <- vapply(1:3, function(i) {
    lab[[1 + sum(r[["conf"]][["mad"]][[i]] >= cut[[i]])]]
  }, "")
  expect_identical(r[["conf"]][["conf"]], want)
  # a ledger of one repeated amount does not conform
  r <- nigtst(rep(4999, 50))
  expect_identical(r[["conf"]][["conf"]], rep("nonconformity", 3))
  expect_identical(r[["dup"]][["count"]], 50L)
  expect_equal(r[["sum"]][["share"]][r[["sum"]][["digit"]] == 49], 1,
               tolerance = 1e-12)
})

test_that("nigtst() orders, cuts and sets aside as documented", {
  x <- c(20, 20, 30, 30, 30, 40, 40, 50, 50, 60)
  d <- nigtst(x, top = 2)[["dup"]]
  # 30 three times, then 20, 40 and 50 twice: the smallest first
  expect_identical(d[["amount"]], c(30, 20))
  expect_identical(nrow(nigtst(x)[["dup"]]), 4L)
  expect_identical(nrow(nigtst(c(12, 13))[["dup"]]), 0L)
  # lo = 0 keeps the amounts below 10 for the digits, not the last two
  r <- nigtst(c(1, 2, 5), lo = 0)
  expect_identical(r[["n"]], 3L)
  expect_true(is.na(r[["chisq"]][["chisq"]]))
  expect_true(is.na(r[["chisq"]][["p"]]))
  expect_identical(sum(r[["last"]][["count"]]), 0L)
  # an amount past the exact range of the digits has no label
  r <- nigtst(1e30)
  expect_true(all(is.na(r[["conf"]][["conf"]])))
  expect_true(is.na(r[["chisq"]][["chisq"]]))
})

test_that("nigtst() refuses what it cannot test", {
  expect_error(nigtst("a"), "nigtst: `x` must be numeric.", fixed = TRUE)
  expect_error(nigtst(c(1, 2, 3)), "no positive amount of at least `lo`")
  expect_error(nigtst(numeric(0)), "no positive amount")
  expect_error(nigtst(c(NA, -20)), "no positive amount")
  expect_error(nigtst(20, lo = -1), "`lo` must be at least 0")
  expect_error(nigtst(20, lo = c(1, 2)), "`lo` must be a single number")
  expect_error(nigtst(20, top = 0), "`top` must be at least 1")
  expect_error(nigtst(20, top = 1.5), "`top` must be a whole number")
})

test_that("rsfac() gives the factors of each subset, largest first", {
  x <- c(120, 135, 110, 1250, 300, 310, 290, 95, 2000)
  v <- c("a", "a", "a", "a", "b", "b", "b", "c", "c")
  r <- rsfac(x, v, cut = 5)
  expect_named(r, c("group", "n", "total", "max", "second", "rsf", "rsfm",
                    "flag"))
  expect_identical(r[["group"]], c("c", "a", "b"))
  expect_identical(r[["n"]], c(2L, 4L, 3L))
  expect_identical(r[["total"]], c(2095, 1615, 900))
  expect_identical(r[["second"]], c(95, 135, 300))
  expect_equal(r[["rsf"]], c(2000 / 95, 1250 / 135, 310 / 300),
               tolerance = 1e-12)
  expect_equal(r[["rsfm"]],
               c(2000 / 95, 1250 / (365 / 3), 310 / (590 / 2)),
               tolerance = 1e-12)
  expect_identical(r[["flag"]], c(TRUE, TRUE, FALSE))
})

test_that("rsfac() handles ties, single amounts and what it sets aside", {
  r <- rsfac(c(5, 5, 1, -3, NA, 7, 8), c(1, 1, 2, 2, 2, NA, "z"))
  # group 1: the largest twice gives 1; 2 and z hold one amount each
  expect_identical(r[["group"]], c("1", "2", "z"))
  expect_identical(r[["rsf"]], c(1, NA, NA))
  expect_identical(r[["n"]], c(2L, 1L, 1L))
  expect_identical(r[["max"]], c(5, 1, 8))
  expect_true(all(is.na(r[["flag"]])))
  # equal factors are ordered by the bytes of the subset
  r <- rsfac(c(4, 2, 4, 2), c("b", "b", "B", "B"))
  expect_identical(r[["group"]], c("B", "b"))
  f <- factor(c("y", "y", "x"))
  expect_identical(rsfac(c(1, 3, 2), f)[["group"]], c("y", "x"))
})

test_that("rsfac() refuses what it cannot compute", {
  expect_error(rsfac("a", "b"), "rsfac: `x` must be numeric.", fixed = TRUE)
  expect_error(rsfac(1:3, 1:2), "`by` must have one label per amount, 3")
  expect_error(rsfac(c(-1, 0), 1:2), "no positive amount with a subset")
  expect_error(rsfac(1:2, c(NA, NA)), "no positive amount with a subset")
  expect_error(rsfac(1:2, 1:2, cut = 0.5), "`cut` must be at least 1")
  expect_error(rsfac(1:2, 1:2, cut = NA), "`cut` must be finite")
})

test_that("rndnum() counts round amounts against the binomial", {
  x <- c(100, 250, 999.99, 30, 12.5, -10, NA)
  r <- rndnum(x, lim = 1000)
  expect_named(r, c("round", "lim"))
  rd <- r[["round"]]
  expect_named(rd, c("group", "mult", "n", "k", "share", "exp", "p"))
  expect_true(all(is.na(rd[["group"]])))
  expect_identical(rd[["mult"]], c(10, 100, 1000))
  expect_identical(rd[["n"]], c(5L, 5L, 5L))
  # multiples of 10: 100, 250, 30; of 100: 100; of 1000: none
  expect_identical(rd[["k"]], c(3, 1, 0))
  expect_identical(rd[["exp"]], c(1e-3, 1e-4, 1e-5))
  p <- 1e-3
  expect_equal(
    rd[["p"]][[1L]],
    10 * p^3 * (1 - p)^2 + 5 * p^4 * (1 - p) + p^5,
    tolerance = 1e-12
  )
  expect_equal(rd[["p"]][[2L]], 1 - (1 - 1e-4)^5, tolerance = 1e-12)
  expect_identical(rd[["p"]][[3L]], 1)
  # the limit: 999.99 in [900, 1000), none in [1000, 1100)
  li <- r[["lim"]]
  expect_identical(li[["w"]], 100)
  expect_identical(c(li[["below"]], li[["above"]]), c(1L, 0L))
  expect_equal(li[["p"]], 0.5, tolerance = 1e-12)
  expect_true(is.na(li[["theta"]]))
  # amounts recorded in whole units
  expect_identical(rndnum(c(10, 15, 20), dp = 0, mult = 10)[["round"]][["k"]],
                   2)
  expect_null(rndnum(c(10, 15))[["lim"]])
})

test_that("rndnum() tests the density of the logs at the limit", {
  set.seed(2)
  x <- round(exp(runif(3000, log(100), log(50000))), 2)
  x <- c(x, round(runif(60, 9500, 9999), 2))
  li <- rndnum(x, lim = 10000, w = 500)[["lim"]]
  d <- rddens(log(x), cut = log(10000))[["tab"]]
  expect_equal(li[["theta"]], d[["theta"]], tolerance = 1e-12)
  expect_equal(li[["se"]], d[["se"]], tolerance = 1e-12)
  expect_equal(li[["pd"]], d[["p"]], tolerance = 1e-12)
  nb <- sum(x >= 9500 & x < 10000)
  na <- sum(x >= 10000 & x < 10500)
  expect_identical(c(li[["below"]], li[["above"]]), c(nb, na))
  expect_equal(li[["p"]], pbinom(nb - 1, nb + na, 0.5, lower.tail = FALSE),
               tolerance = 1e-12)
  expect_lt(li[["theta"]], 0)
})

test_that("rndnum() gives a row per subset, by the bytes of the labels", {
  r <- rndnum(c(100, 250, 999.99, 30, 7), by = c("b", "a", "a", "b", NA),
              lim = 1000, mult = 100)
  expect_identical(r[["round"]][["group"]], c("a", "b"))
  expect_identical(r[["round"]][["k"]], c(0, 1))
  expect_identical(r[["round"]][["n"]], c(2L, 2L))
  expect_identical(r[["lim"]][["group"]], c("a", "b"))
  expect_identical(r[["lim"]][["below"]], c(1L, 0L))
  # both bands empty
  expect_true(is.na(r[["lim"]][["p"]][[2L]]))
})

test_that("rndnum() refuses what it cannot test", {
  expect_error(rndnum("a"), "rndnum: `x` must be numeric.", fixed = TRUE)
  expect_error(rndnum(1:3, by = 1:2), "`by` must have one label per amount")
  expect_error(rndnum(c(0, -1)), "`x` holds no positive amount")
  expect_error(rndnum(1:2, by = c(NA, NA)), "no positive amount")
  expect_error(rndnum(1, dp = 1.5), "`dp` must be a whole number")
  expect_error(rndnum(1, dp = 7), "`dp` must be between 0 and 6")
  expect_error(rndnum(1, mult = c(10, -1)), "`mult` must be positive")
  expect_error(rndnum(1, mult = 2.5), "`mult` must be a whole number")
  expect_error(rndnum(1, lim = 0), "`lim` must be positive")
  expect_error(rndnum(1, lim = 10, w = -1), "`w` must be positive")
})

test_that("ssdup() finds exact and same-same-different duplicates", {
  p <- data.frame(
    inv = c("A1", "A1", "A2", "B7", "B7", "C3", "B7"),
    amt = c(500, 500, 120, 980, 980, 75, 980),
    vendor = c("v1", "v1", "v1", "v2", "v3", "v2", "v2")
  )
  r <- ssdup(p, same = c("inv", "amt"), diff = "vendor")
  expect_named(r, c("type", "grp", "row", "n", "inv", "amt", "vendor"))
  # exact: rows 1-2 and rows 4, 7; same-same-different: rows 4, 5, 7
  expect_identical(r[["type"]], c(rep("sss", 4), rep("ssd", 3)))
  expect_identical(r[["grp"]], c(1L, 1L, 2L, 2L, 1L, 1L, 1L))
  expect_identical(r[["row"]], c(1L, 2L, 4L, 7L, 4L, 5L, 7L))
  expect_identical(r[["n"]], c(2L, 2L, 2L, 2L, 3L, 3L, 3L))
  expect_identical(r[["vendor"]], p[["vendor"]][r[["row"]]])
  # without diff, the exact duplicates on same only
  r <- ssdup(p, "vendor")
  expect_identical(unique(r[["type"]]), "sss")
  expect_identical(r[["row"]], c(1L, 2L, 3L, 4L, 6L, 7L))
  expect_identical(r[["grp"]], c(1L, 1L, 1L, 2L, 2L, 2L))
})

test_that("ssdup() compares as text, missing values equal", {
  d <- data.frame(a = c(10, 10.0, NA, NA, 3), b = c("x", "y", "z", "z", "x"))
  r <- ssdup(d, "a", "b")
  expect_identical(r[["type"]], c("sss", "sss", "ssd", "ssd"))
  expect_identical(r[["row"]], c(3L, 4L, 1L, 2L))
  # a label holding the join cannot meet two labels
  e <- data.frame(u = c("a\rb", "a"), v = c("", "b\r"))
  expect_identical(nrow(ssdup(e, c("u", "v"))), 0L)
  z <- ssdup(data.frame(a = 1:3, b = 1:3), "a", "b")
  expect_identical(nrow(z), 0L)
  expect_named(z, c("type", "grp", "row", "n", "a", "b"))
  f <- data.frame(a = factor(c("k", "k")), b = c(1, 2))
  expect_identical(ssdup(f, "a", "b")[["type"]], c("ssd", "ssd"))
})

test_that("ssdup() refuses what it cannot group", {
  p <- data.frame(a = 1:2, b = 1:2)
  expect_error(ssdup(1:3, "a"), "ssdup: `data` must be a data frame.",
               fixed = TRUE)
  expect_error(ssdup(p, 1), "`same` must be column names")
  expect_error(ssdup(p, character(0)), "`same` must be column names")
  expect_error(ssdup(p, "a", NA_character_), "`diff` must be column names")
  expect_error(ssdup(p, "a", "a"), "in both `same` and `diff`")
  expect_error(ssdup(p, "zz"), "ssdup: no such column(s): zz.",
               fixed = TRUE)
  q <- cbind(data.frame(a = 1:2), data.frame(a = 1:2))
  expect_error(ssdup(q, "a"), "two columns named a")
})

test_that("rndnum() refuses amounts whose digits a double does not hold", {
  expect_error(rndnum(c(1e15, 2e15, 1e300)),
               "rndnum: `x` holds amounts of 2^53 / 10^dp or more",
               fixed = TRUE)
  expect_error(rndnum(c(1e14, 3), dp = 2), "2^53 / 10^dp", fixed = TRUE)
  expect_silent(r <- rndnum(c(1e13, 3), dp = 2))
  expect_identical(r$round$k, c(1, 1, 1))
})
