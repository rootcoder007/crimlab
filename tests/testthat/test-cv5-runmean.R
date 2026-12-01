# Op 0 of the primitive entry with a = 1 sums in double, as on platforms
# whose long double is double, so a sum past the double range takes the
# running mean there too.

test_that("the mean falls back to a running mean when the sum overflows", {
  m <- function(x) crimlab:::.pcall(0L, x, a = 1)
  # 1e308 + 1e308 overflows a double accumulator on every platform
  expect_equal(m(c(1e308, 1e308, -1e308)), 1e308 / 3, tolerance = 1e-15)
  expect_identical(m(c(.Machine$double.xmax, .Machine$double.xmax)),
                   .Machine$double.xmax)
  # a non-finite value is returned as the sum gives it, no fallback
  expect_identical(m(c(1e308, 1e308, Inf)), Inf)
  # the default path (long double where it is wider) agrees
  expect_equal(cmn(c(1e308, 1e308, -1e308)), 1e308 / 3, tolerance = 1e-15)
  expect_identical(m(c(1, 2, 3, 4)), 2.5)
})
