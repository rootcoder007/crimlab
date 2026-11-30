# Workload staffing against the worked cases of its sources.

test_that("Delaware, Ohio (Wilson and Weiss 2014, tables 3.10 to 3.12)", {
  r <- ptstaf(c(one = 3673, two = 5280, three = 2124), tpc = 1,
              days = 365, share = 0.25, srf = 1.8)
  expect_output(print(r))
  t <- r$tab
  expect_equal(t$busy, c(3673, 5280, 2124) / 2920, tolerance = 1e-15)
  # the report's columns, rounded to two decimals
  expect_equal(round(t$busy, 2), c(1.26, 1.81, 0.73))
  expect_equal(round(t$duty, 2), c(5.03, 7.23, 2.91))
  expect_equal(round(t$asgn, 2), c(9.06, 13.02, 5.24))
  expect_identical(t$nint, c(10, 14, 6))
  expect_identical(r$tot, 30)
  expect_identical(t$per, c("one", "two", "three"))
})

test_that("calls, time per call and back-up units", {
  # Rockford-style: 25 per cent more units than calls, 31 minutes a call
  r <- ptstaf(36517, tpc = 31 / 60, bkup = 0.25, share = 1 / 3)$tab
  expect_equal(r$work, 36517 * 1.25 * 31 / 60, tolerance = 1e-15)
  expect_equal(r$duty, r$work / 2920 * 3, tolerance = 1e-15)
})

test_that("ICMA Rule of 60 example and the saturation index", {
  r <- ptstaf(c(7.52, 7.12), 1, plen = 1, days = 1, share = 0.6,
              srf = 1 / 0.75, on = c(10, 12))$tab
  expect_equal(round(r$duty, 1), c(12.5, 11.9))
  expect_identical(r$nint, c(17, 16))
  expect_equal(r$si, c(7.52 / 10, 7.12 / 12), tolerance = 1e-15)
})

test_that("a whole number of officers is not lifted by rounding", {
  expect_identical(ptstaf(2920, 1, share = 1, srf = 5)$tab$nint, 5)
  expect_identical(ptstaf(0, 1)$tab$nint, 0)
})

test_that("refusals in words", {
  expect_error(ptstaf(-1, 1), "`cfs` must be at least 0")
  expect_error(ptstaf(1, 1, share = 0), "`share` must be positive")
  expect_error(ptstaf(1, 1, share = 2), "`share` must be between 0 and 1")
  expect_error(ptstaf(1:3, 1:2), "recycle")
  expect_error(ptstaf(1, 1, on = 0), "`on` must be positive")
})
