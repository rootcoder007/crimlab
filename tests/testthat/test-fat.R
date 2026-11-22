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
  expect_equal(r[["sum"]][["share"]][r[["sum"]][["digit"]] == 49], 1)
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
