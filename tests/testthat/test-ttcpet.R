test_that("ttcpet follows eq. 11.1 to 11.3 of Lord et al. (2021)", {
  g <- c(30, 25, 20, 15, 12, 10, 11, 13)
  f <- c(20, 20, 20, 20, 19, 17, 15, 14)
  r <- ttcpet(g, f, rep(14, 8), dt = 0.5, thr = 3)
  expect_output(print(r))
  expect_no_error(drw(plot(r)))
  tt <- c(5, 25 / 6, 20 / 6, 2.5, 12 / 5, 10 / 3, 11, Inf)
  expect_equal(r$ttc, tt, tolerance = 1e-12)
  b <- tt <= 3
  expect_equal(r$tet, 2 * 0.5, tolerance = testthat_tolerance())
  expect_equal(r$tit, sum(3 - tt[b]) * 0.5, tolerance = 1e-12)
  expect_equal(r$min, 2.4)
  p <- ttcpet(tout = c(10.2, 33), tin = c(11.5, 33.8))
  expect_equal(p$pet, c(1.3, 0.8), tolerance = 1e-12)
  expect_null(p$ttc)
})

test_that("ttcpet refusals", {
  expect_error(ttcpet(), "give `gap`")
  expect_error(ttcpet(1:2, 1, 1), "one value per value of `gap`")
  expect_error(ttcpet(tout = 2, tin = 1), "overlap")
  expect_error(ttcpet(-1, 1, 0), "at least 0")
})
