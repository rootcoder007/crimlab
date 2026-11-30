# Tests of R/ptintv.R (moved here from test-traffic.R).

test_that("ptintv: the PAM formulas", {
  r <- ptintv(120, units = 3, speed = 20, fu = 0.4)
  expect_equal(r$pi, 120 / (3 * 20 * 0.4), tolerance = testthat_tolerance())
  u <- ptintv(120, speed = 20, pi = 2, wc = 84, slen = 8)
  # D.2.14 with full uncommitted time: M W / (7 S L PI)
  expect_equal(u$npp, 120 * 84 / (7 * 20 * 8 * 2),
      tolerance = testthat_tolerance())
  expect_equal(ptintv(120, units = u$units, speed = 20)$pi * 84 / 168, 2,
      tolerance = testthat_tolerance())
  expect_error(ptintv(1, speed = 1), "give `units`")
})
