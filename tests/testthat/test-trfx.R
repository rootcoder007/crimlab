# Tests of R/trfx.R (moved here from test-traffic.R).

test_that("trfx: exposure as the MTO metadata defines it", {
  r <- trfx(aadt = c(19800, 5200), len = c(0.23, 4.1), year = c(1988, 2023),
            dhv = c(10, 12), dsplit = c(70, 55), trk = c(21.8, 8),
            n = c(3, 4), yrs = 1)
  expect_identical(r$days, c(366, 365))
  expect_equal(r$vkt, c(19800 * 0.23 * 366, 5200 * 4.1 * 365),
      tolerance = testthat_tolerance())
  expect_equal(r$mvkm, r$vkt / 1e6, tolerance = testthat_tolerance())
  expect_equal(r$dhvv, c(1980, 624), tolerance = testthat_tolerance())
  expect_equal(r$ddhv, c(1980 * 0.7, 624 * 0.55),
      tolerance = testthat_tolerance())
  expect_equal(r$aadtt, c(19800 * 0.218, 5200 * 0.08),
      tolerance = testthat_tolerance())
  expect_equal(r$rate, c(3, 4) / r$mvkm, tolerance = testthat_tolerance())
  # HSM chapter 4: 22,000 entering vehicles a day over 3 years, 34 crashes
  i <- trfx(tev = 22000, n = 34, yrs = 3)
  expect_equal(round(i$mev, 1), 24.1)
  expect_equal(round(i$rate, 2), 1.41)
  # missing volumes propagate
  expect_true(is.na(trfx(c(NA, 5), c(1, 1))$vkt[1]))
  expect_error(trfx(1:2, 1), "one value per row, 2")
  expect_error(trfx(tev = 1, aadt = 1), "not both")
  expect_error(trfx(-1, 1), "finite numbers from 0")
})
