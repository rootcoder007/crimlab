# The print and plot methods of the tunnelling, comparison, local-minimum
# and shape results (smxtnl, smxtun, smxcmp, smxsim, smxloc, smxlsm,
# shpfit, shpnr, shpsim, losord): each draws on a null device, returns
# invisibly what it drew, and refuses what it cannot draw.

dl4p <- function() {
  D <- matrix(1 / sqrt(6), 4, 4)
  diag(D) <- 0
  D
}
d6p <- function() as.matrix(dist(cbind(c(0, 1, 3, 4, 7, 9))))
zsh <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
             c(2, -1, 10, -10, 9, -5, 7, -7, 1))

test_that("smxtnl prints its trace and draws the slice and the majorizers", {
  r <- smxtnl(dl4p(), X = cbind(c(-3, -1, 1, 3), 0) / 6, ntun = 3)
  expect_output(print(r))
  expect_no_error(drw(plot(r)))
  expect_output(print(r), "Tunnelling: stress")
  expect_identical(drw(plot(r)), r)
  expect_identical(drw(plot(r, which = "major", main = "M")), r)
  r0 <- smxtnl(dl4p(), X = cbind(c(-3, -1, 1, 3), 0) / 6, ntun = 0)
  expect_error(drw(plot(r0)), "no tunnelling step")
})

test_that("smxtun draws its grid of iterations", {
  D <- dl4p()
  X <- cbind(c(-3, -1, 1, 3), 0) / 6
  g <- smxtun(D, X, lambda = c(1 / 2, 1 / 3), omega = c(1, 2))
  expect_identical(drw(plot(g, main = "I")), g)
})

test_that("smacf draws its starts, its smoothing curve and its surfaces", {
  D <- d6p()
  m <- smacf(D, nstart = 3)
  expect_identical(drw(plot(m, which = "starts")), m$starts)
  expect_error(drw(plot(smacf(D), which = "starts")), "one start")
  expect_silent(drw(plot(m, which = "smooth")))
  expect_s3_class(drw(plot(m, which = "contour", D = D, ngrid = 11)), "smxsrf")
  expect_s3_class(drw(plot(m, which = "surface", D = D, ngrid = 11)), "smxsrf")
  expect_error(drw(plot(m, which = "surface")), "dissimilarities of the fit")
  expect_error(drw(plot(smacf(D, ndim = 1), which = "surface", D = D)),
               "two dimensions")
})

