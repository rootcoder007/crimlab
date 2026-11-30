# The plots of erlcyc(), erlinf() and erlisa() (R/erlcycp.R): each draws
# on a null device.

test_that("cyclic staffing results draw", {
  e <- erlcyc(lbar = 256, ra = 1, mu = 16, tgt = 0.2, rules = c("savg",
                                                                 "smax"))
  expect_no_error(drw(plot(e)))
  expect_no_error(drw(plot(erlinf(lbar = 200, ra = 0.5, mu = 2, cyc = 48))))
  expect_no_error(drw(plot(erlisa(lbar = 20, ra = 0.8, mu = 2, tgt = 0.2,
                                  pat = 0.5, nrec = 96, nint = 48))))
})
