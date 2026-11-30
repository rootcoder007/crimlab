# Tests of R/smxloc.R (moved here from test-smxplt.R).

d6p <- function() as.matrix(dist(cbind(c(0, 1, 3, 4, 7, 9))))

test_that("smxloc prints its minima, draws its histogram and configurations", {
  r <- smxloc(d6p(), nstart = 6, seed = 2)
  expect_output(print(r))
  expect_no_error(drw(plot(r)))
  expect_output(print(r), "local minima of 6 starts")
  expect_identical(drw(plot(r)), r)
  expect_identical(drw(plot(r, which = "minima")), r)
  expect_identical(drw(plot(r, which = "config", lab = letters[1:6])), r)
  r1 <- smxloc(d6p(), ndim = 1, nstart = 3, seed = 2)
  expect_error(drw(plot(r1, which = "config")), "two dimensions")
  s <- smxlsm(n = 5, ndim = 2, nstart = 3)
  expect_output(print(s))
})
