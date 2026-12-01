nash <- c(36.1627, -86.7816)
dd <- as.Date("2018-06-21") + 0:5

test_that("vodprp refuses dates and times it cannot read", {
  g <- rep("a", 6)
  expect_error(vodprp(1:6, rep(12, 6), g, nash[1], nash[2]),
               "`date` must be dates, as \"2018-06-21\"")
  expect_error(vodprp(character(0), numeric(0), character(0), nash[1],
                      nash[2]),
               "`date` must have at least one value")
  expect_error(vodprp(dd, list(1, 2, 3, 4, 5, 6), g, nash[1], nash[2]),
               "`time` must be hours or text as \"HH:MM\"")
})

test_that("vodprp reads factor times with seconds", {
  a <- vodprp(dd, factor(rep("20:30:36", 6)), rep("a", 6), nash[1],
              nash[2])$stops
  b <- vodprp(dd, rep(20 + 30 / 60 + 36 / 3600, 6), rep("a", 6), nash[1],
              nash[2])$stops
  expect_identical(a, b)
})

test_that("vodprp prints midnight times and takes an unnamed `x`", {
  set.seed(4)
  n <- 120
  d <- as.Date("2018-01-01") + sample(0:364, n, TRUE)
  tm <- c(rep(0, 10), runif(n - 10, 17, 23))
  g <- sample(c("a", "b"), n, TRUE)
  r <- vodprp(d, tm, g, nash[1], nash[2], tz = -5,
              x = cbind(runif(n)))
  r0 <- vodprp(d, tm, g, nash[1], nash[2], tz = -5)
  expect_output(v <- print(r), "% of the times are exactly 0:00")
  expect_identical(v, r)
  # the covariate enters the adjusted odds ratio, not the raw one
  expect_identical(r$or$raw, r0$or$raw)
  expect_false(identical(r$or$adj, r0$or$adj))
  expect_error(vodprp(d, tm, g, nash[1], nash[2], tz = -5, by = 1:2),
               "`by` must have one value per stop, 120")
})

test_that("vrfpol uses the high-rate bound and an open reference", {
  r <- vrfpol("no2", demo = TRUE, hirate = TRUE)
  expect_identical(r$status, "ok")
  i <- vrfpol("no2", demo = TRUE, ref = Inf)
  expect_identical(i$status, "assumption_failure")
  # with no finite reference every row counts as exposed
  expect_identical(i$inputs$expoprev, 1)
  expect_match(polrpttxt(i), "[FAIL]", fixed = TRUE)
})

test_that("vrfpol reads numeric NAPS values and reports a pipeline error", {
  f <- tempfile(fileext = ".csv")
  writeLines(c("value,unit", "10,ppb", "20,ppb"), f)
  expect_message(r <- vrfpol("no2", expcsv = f), "2 NO2 row")
  expect_identical(r$status, "ok")
  e <- vrfpol("no2", y = "ihd", demo = TRUE)
  expect_identical(e$status, "error")
  expect_match(e$error, "Unknown outcome 'ihd'")
})

test_that("the HTML table handles no change, a lag and row notes", {
  f <- tempfile(fileext = ".html")
  on.exit(unlink(f), add = TRUE)
  yoyhtml(yoypx(c(3, 3, 3), 2021:2023), f)
  expect_true(file.exists(f))
  yoyhtml(yoypx(c(4, 5, 6, 7), 2020:2023, lag = 2), f, lag = 2)
  h <- paste(readLines(f, warn = FALSE), collapse = "\n")
  expect_match(h, "the first 2 periods have nothing to compare with")
  expect_match(h, "they show no change")
  yoyhtml(yoypx(c(0, 5, 6), 2021:2023), f)
  h <- paste(readLines(f, warn = FALSE), collapse = "\n")
  expect_match(h, "note: earlier period is 0")
})
