# Hour-of-week profile against counts by hand.

test_that("hours of the week, exposure and means", {
  t0 <- as.POSIXct("2026-01-05 00:00:00", tz = "UTC") # a Monday
  # three events on Monday 00:xx, one on Sunday 23:xx, over two weeks
  tt <- t0 + c(60, 120, 7 * 86400 + 30, 6 * 86400 + 23 * 3600 + 5)
  p <- howprf(tt)
  expect_output(print(p))
  expect_identical(p$weeks, 2)
  expect_identical(p$tab$n[1], 3)
  expect_identical(p$tab$n[168], 1)
  expect_identical(p$tab$expo, rep(2L, 168))
  expect_equal(p$tab$mean[1], 1.5)
  expect_identical(p$tab$day[c(1, 168)], c("Mon", "Sun"))
  expect_equal(p$tab$share[1], 3 / 4, tolerance = testthat_tolerance())
  expect_equal(p$tab$ratio[1], 1.5 / (4 / 336),
      tolerance = testthat_tolerance())
  # Garwood limits by the chi-square form
  expect_equal(p$tab$lo[1], qchisq(0.025, 6) / 2 / 2, tolerance = 1e-12)
  expect_equal(p$tab$hi[1], qchisq(0.975, 8) / 2 / 2, tolerance = 1e-12)
  expect_equal(p$tab$hi[2], qchisq(0.975, 2) / 2 / 2, tolerance = 1e-12)
  expect_identical(p$tab$lo[2], 0)
})

test_that("a local offset moves events across days", {
  t0 <- as.POSIXct("2026-01-05 02:00:00", tz = "UTC") # Mon 02:00 UTC
  p <- howprf(t0, tz = -5) # Sunday 21:00 at UTC-5
  expect_identical(p$tab$n[p$tab$day == "Sun" & p$tab$hour == 21], 1)
  # the window is the week of Monday 00:00 local
  # Monday 29 December 2025 00:00 at UTC-5 is 05:00 UTC
  expect_identical(p$from,
                   as.numeric(as.POSIXct("2025-12-29 05:00", tz = "UTC")))
})

test_that("a window that is not whole weeks has unequal exposure", {
  t0 <- as.numeric(as.POSIXct("2026-01-05", tz = "UTC"))
  p <- howprf(t0 + 3600, from = t0, to = t0 + 8 * 86400)
  expect_identical(p$tab$expo[1:24], rep(2L, 24))
  expect_identical(p$tab$expo[25:48], rep(1L, 24))
  expect_equal(p$weeks, 8 / 7, tolerance = testthat_tolerance())
})

test_that("weights, missing times and refusals", {
  t0 <- as.numeric(as.POSIXct("2026-01-05", tz = "UTC"))
  p <- howprf(c(t0, t0 + 10, NA), w = c(2, 3, 4), narm = TRUE)
  expect_identical(p$tab$n[1], 5)
  expect_identical(p$miss, 4)
  expect_error(howprf(c(t0, NA)), "1 missing values")
  expect_error(howprf("a"), "`time` must be date-times")
  expect_error(howprf(t0, w = 1:2), "one count per value of `time`, 1")
  expect_error(howprf(t0, from = t0 + 10, to = t0 + 20), "outside the window")
  expect_error(howprf(t0, from = t0 + 10, to = t0), "before `to`")
  expect_error(howprf(t0, tz = 30), "`tz` must be between -24 and 24")
})
