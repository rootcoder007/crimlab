# Plot methods of the shape-fit studies (shpsim.R): the Newton-Raphson and
# majorisation surfaces and the box plots of the simulation.

test_that("plot.shpnr draws both surfaces and restores par", {
  z <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
             c(2, -1, 10, -10, 9, -5, 7, -7, 1))
  r <- shpnr(z, step = 10, nstart = 5)
  k <- keeps(plot(r))
  expect_false(k$visible)
  expect_true(k$par)
  expect_identical(k$value, r)
  expect_identical(drw(plot(r, theta = 10, main = "m")), r)
})

test_that("plot.shpsim draws one panel per angle", {
  s <- shpsim(n = c(3, 6), angle = c(90, 360), nrep = 3)
  k <- keeps(plot(s))
  expect_false(k$visible)
  expect_true(k$par)
  expect_identical(k$value, s)
  expect_identical(drw(plot(s, err = s$cells$err[2], main = "e")), s)
})
