# Tests of R/shpsim.R (moved here from test-smxplt.R).

zsh <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
             c(2, -1, 10, -10, 9, -5, 7, -7, 1))

test_that("shpnr and shpsim draw the figures of Van Deun and Groenen", {
  r <- shpnr(zsh, step = 20, nstart = 2)
  expect_no_error(drw(plot(r)))
  expect_identical(drw(plot(r, main = "N")), r)
  s <- shpsim(n = c(3, 4), err = 0.05, angle = c(90, 360), nrep = 3)
  expect_no_error(drw(plot(s)))
  expect_identical(drw(plot(s)), s)
})
