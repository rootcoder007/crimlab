# The formulas of the help pages of R/fp.R, computed from their
# definitions in plain R and compared with the functions.

test_that("co2int() returns the table's row, or the number given", {
  tab <- co2inttab()
  i <- match("CA-ON", tab$location)
  expect_equal(co2int("ca-on")$g_per_kwh, tab$g_per_kwh[i],
      tolerance = testthat_tolerance())
  expect_equal(co2int(123.5)$g_per_kwh, 123.5)
  f <- co2int("CA-XX")
  expect_equal(f$g_per_kwh, tab$g_per_kwh[match("CA", tab$location)],
      tolerance = testthat_tolerance())
  expect_length(f$note, 1L)
})

test_that("co2fp() model energy and emissions follow the formula", {
  fp <- co2fp(sum(sqrt(seq_len(2e4))), loc = 30, usage = 0.5,
              cpupwrw = 65, memgb = 16, pue = 1.67, mthd = "model")
  t <- fp$durs / 3600
  expect_equal(fp$enekwh$cpu, t * 65 * 0.5 / 1000 * 1.67,
               tolerance = 1e-12)
  expect_equal(fp$enekwh$memory, t * 16 * 0.3725 / 1000 * 1.67,
               tolerance = 1e-12)
  expect_equal(fp$enekwh$total, fp$enekwh$cpu + fp$enekwh$memory,
               tolerance = 1e-12)
  expect_equal(fp$co2eg, fp$enekwh$total * 30, tolerance = 1e-12)
})

test_that("fpeqv() divides by its two factors", {
  e <- fpeqv(1200)
  expect_equal(e$carkm, 1200 / 175, tolerance = 1e-15)
  expect_equal(e$treemon, 1200 / 917, tolerance = 1e-15)
})
