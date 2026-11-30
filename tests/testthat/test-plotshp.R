# Tests of R/plotshp.R (moved here from test-smxplt.R).

zsh <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
             c(2, -1, 10, -10, 9, -5, 7, -7, 1))

test_that("shpfit draws its ball, its contours and its surface", {
  f <- shpfit(zsh)
  expect_true(is.matrix(drw(plot(f, zsh))))
  expect_silent(drw(plot(f, zsh, which = "contour", ngrid = 11)))
  expect_silent(drw(plot(f, zsh, which = "surface", ngrid = 11)))
  expect_error(drw(plot(f, zsh[, 1, drop = FALSE])), "two-column points")
})
