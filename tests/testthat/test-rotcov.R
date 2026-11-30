# Rotation cover against hand counts.

test_that("2-2-3 rotation, four 12-hour squads: every hour covered once", {
  r <- rotcov(runs = c(2, 2, 3, 2, 2, 3), len = 12, start = c(7, 7, 19, 19),
              off = c(0, 7, 0, 7))
  expect_identical(r$days, 14)
  expect_true(all(r$cov == 1))
  # 12 hours x 7 of 14 days on x 7 = 42 hours a week
  expect_identical(r$wkh, 42)
  expect_identical(r$nsq, 4)
})

test_that("five on, two off: hours, squads and the cover by hand", {
  r <- rotcov(runs = c(5, 2), len = 8, start = 8, off = 0)
  expect_identical(r$wkh, 40)
  expect_equal(r$nsq, 7 / 5 * 3, tolerance = testthat_tolerance())
  # day 0..4 on from 08:00 to 16:00, days 5 and 6 off
  m <- matrix(r$cov, 24)
  expect_identical(colSums(m), c(8, 8, 8, 8, 8, 0, 0))
  expect_identical(which(m[, 1] == 1) - 1L, 8:15)
})

test_that("four on, four off over the 56 days that bring back the week", {
  r <- rotcov(runs = c(4, 4), len = 12, start = c(6, 18), off = c(0, 0))
  expect_identical(r$days, 56)
  expect_identical(sum(r$cov), 2 * 12 * 28)
  # a night shift wraps past midnight into the next day
  m <- matrix(r$cov, 24)
  expect_identical(m[1:6, 2], rep(1, 6))
})

test_that("staff-hours short and in surplus against a requirement", {
  r <- rotcov(runs = c(5, 2), len = 8, start = 8, off = 0:4, size = 2,
              need = 8)
  cov <- r$cov
  expect_equal(r$short, sum(pmax(8 - cov, 0)), tolerance = testthat_tolerance())
  expect_equal(r$surp, sum(pmax(cov - 8, 0)), tolerance = testthat_tolerance())
  w <- rotcov(c(1, 0), 24, start = 0, need = rep(1, 168))
  expect_identical(w$short, 84)
})

test_that("refusals in words", {
  expect_error(rotcov(), "as `pat` or as `runs`")
  expect_error(rotcov(1, runs = c(1, 1)), "as `pat` or as `runs`")
  expect_error(rotcov(runs = c(2, 2, 3)), "even count")
  expect_error(rotcov(runs = c(2, 0)), "`runs` must be positive")
  expect_error(rotcov(c(0, 0)), "at least one day on")
  expect_error(rotcov(c(1, 2)), "`pat` must be between 0 and 1")
  expect_error(rotcov(1, len = 25), "`len` must be between 1 and 24")
  expect_error(rotcov(1, start = 1:3, off = 1:2), "recycle")
  expect_error(rotcov(1, need = 1:5), "1, 24 or 168 values, not 5")
})

test_that("runs and the day-by-day pattern give the same cover", {
  a <- rotcov(runs = c(2, 2, 3, 2, 2, 3), len = 12, start = 7)
  b <- rotcov(c(1, 1, 0, 0, 1, 1, 1, 0, 0, 1, 1, 0, 0, 0), len = 12,
              start = 7)
  expect_identical(a$cov, b$cov)
})
