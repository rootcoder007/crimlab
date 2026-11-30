# The plots of qdes() and qdesv() (R/qdesp.R): each draws on a null device
# and returns the result it drew, invisibly.

test_that("qdes and qdesv results draw", {
  q <- qdes(lbar = 1.5, ra = 0, mu = 1, s = 2, cyc = 20, plen = 20,
            nrec = 5, nrep = 2, seed = 1)
  expect_no_error(drw(plot(q)))
  v <- qdesv(lbar = 0.8, ra = 0, mu = 1, s = 1, cv2 = c(0, 1), cyc = 20,
             plen = 20, nrec = 5, nrep = 2)
  expect_no_error(drw(plot(v)))
})
