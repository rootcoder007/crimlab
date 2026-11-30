# The shift-relief factor against the worked cases of its sources.

test_that("Wilson and Weiss (2014), tables 3.5 to 3.7", {
  r <- srfac(c(8, 10, 12), c(1222.5, 1950.5, 2704))$tab
  expect_equal(r$srf, c(2920 / 1697.5, 3650 / 1699.5, 4380 / 1676),
               tolerance = 1e-15)
  # the report's rounded values: 1.7, 2.1, 2.6
  expect_equal(round(r$srf, 1), c(1.7, 2.1, 2.6))
  # round-the-clock cover: 3, 2.4 and 2 shifts a day
  expect_equal(r$nper, r$srf * 24 / c(8, 10, 12), tolerance = 1e-15)
  # the report: 1.7 x 3 = 5.1 officers on 8-hour shifts, 2.6 x 2 = 5.2 on
  # 12-hour shifts
  expect_equal(round(round(r$srf[c(1, 3)], 1) * c(3, 2), 1), c(5.1, 5.2))
})

test_that("Police Allocation Manual, worksheet 8.2", {
  r <- srfac(8, 275.2 + 138.7, aww = 40)$tab
  # 365 x 40 / 7 = 2,085.71 paid hours, 1,671.81 on patrol, SRF 1.747
  expect_equal(r$avail, 365 * 40 / 7 - 413.9, tolerance = 1e-15)
  expect_equal(round(r$avail, 2), 1671.81)
  expect_equal(round(r$srf, 3), 1.747)
  # a post covered 24 hours a day: three 8-hour shifts
  expect_equal(r$nper, 3 * 2920 / r$avail, tolerance = 1e-15)
})

test_that("PAM state version and Fritsch, Liederbach and Taylor (2009)", {
  # 1,770 on-duty hours a year, 8-hour shifts: SRF 1.65
  expect_equal(round(srfac(8, 2920 - 1770)$tab$srf, 2), 1.65)
  # 1,550 net hours: one position around the clock needs 5.65 officers
  r <- srfac(8, 2920 - 1550)$tab
  expect_equal(r$nper, 8760 / 1550, tolerance = 1e-14)
  expect_equal(round(r$nper, 2), 5.65)
})

test_that("costs of a shortfall", {
  r <- srfac(8, 1222.5, wage = 50, short = 2000, posts = 4)$tab
  expect_equal(r$ot, 2000 * 50 * 1.5, tolerance = testthat_tolerance())
  expect_equal(r$st, 2000 * 50, tolerance = testthat_tolerance())
  expect_equal(r$fte, 2000 / 1697.5, tolerance = 1e-15)
  expect_equal(r$nall, 4 * r$nper, tolerance = testthat_tolerance())
})

test_that("refusals in words", {
  expect_error(srfac(8, 3000), "scheme 1 leaves -80 available hours")
  expect_error(srfac(0, 10), "`len` must be positive")
  expect_error(srfac(25, 10), "`len` must be between 0 and 24")
  expect_error(srfac(8, -1), "`off` must be at least 0")
  expect_error(srfac(c(8, 10, 12), c(1, 2)), "recycle")
  expect_error(srfac(8, 10, aww = 0), "`aww` must be positive")
})
