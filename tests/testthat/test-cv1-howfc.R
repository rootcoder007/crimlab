# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# howprf() and fcacc(): their prints, the empty window, dates and
# infinite times, and intervals of the wrong length

test_that("print.howprf shows the mean of each hour and day", {
  t0 <- as.POSIXct("2024-01-01 00:00:00", tz = "UTC")
  r <- howprf(t0 + c(1, 2, 25) * 3600)
  out <- capture.output(v <- print(r))
  expect_identical(v, r)
  expect_identical(out[1L], "howprf: 3 events over 1 weeks")
  expect_match(out[2L], "Mon +Tue +Wed +Thu +Fri +Sat +Sun")
})

test_that("howprf() needs a window without events, takes dates", {
  expect_error(howprf(numeric(0)),
               "there are no events: give `from` and `to`", fixed = TRUE)
  r <- howprf(numeric(0), from = as.Date("2024-01-01"),
              to = as.Date("2024-01-08"))
  expect_identical(r$tot, 0)
  expect_identical(r$weeks, 1)
  expect_identical(r$from, as.numeric(as.Date("2024-01-01")) * 86400)
  expect_error(howprf(c(1, Inf)), "`time` must be finite", fixed = TRUE)
})

test_that("print.fcacc shows the intervals and the pinball loss", {
  y <- c(1, 5, 9)
  r <- fcacc(y, c(2, 5, 6), lo = c(0, 4, 6), hi = c(2, 6, 8), level = 0.8,
             q = cbind(c(1.5, 4.5, 7), c(2.5, 5.5, 8)), tau = c(0.1, 0.9))
  out <- capture.output(v <- print(r))
  expect_identical(v, r)
  expect_identical(out[1L], "fcacc: accuracy of 3 forecasts")
  expect_gte(length(out), 8L)
  s <- fcacc(y, c(2, 5, 6))
  expect_length(capture.output(print(s)), 3L)
  expect_error(fcacc(y, c(2, 5, 6), lo = c(0, 4), hi = c(2, 6)),
               "`lo` and `hi` must have one value per value of `y`, 3",
               fixed = TRUE)
})
