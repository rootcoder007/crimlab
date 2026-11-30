# A synthetic tread rotated by th degrees and scaled by s about the
# centre of a 128-pixel grid, generated analytically (no resampling).
wp7fm <- function(th, s, dr = 0) {
  f <- function(x, y) {
    0.5 + 0.25 * sin(x / 2.3) * cos(y / 3.1) +
      0.25 * ((x %/% 6 + y %/% 9) %% 2) * exp(-((x - 40)^2 + (y - 30)^2) / 900)
  }
  t <- th * pi / 180
  outer(0:127 + dr, 0:127, function(r, c) {
    x <- c - 64
    y <- r - 64
    f((cos(t) * x + sin(t) * y) / s + 64, (-sin(t) * x + cos(t) * y) / s + 64)
  })
}

test_that("fmreg recovers rotation and scale within the grid resolution", {
  a <- wp7fm(0, 1)
  for (cs in list(c(30, 1.2), c(-50, 0.8), c(100, 1), c(10, 1.5))) {
    g <- fmreg(a, wp7fm(cs[1], cs[2]))
    d <- (g$angle - cs[1] + 180) %% 360 - 180
    expect_lt(abs(d), g$res[["angle"]])
    expect_lt(abs(log(g$scale / cs[2])), log(g$res[["scale"]]))
  }
  expect_output(print(g), "Fourier-Mellin: rotation")
})

test_that("fmreg resolves the half turn and finds the remaining shift", {
  a <- wp7fm(0, 1)
  g <- fmreg(a, wp7fm(100, 1))
  expect_lt(abs(g$angle - 100), 1)
  # a pure translation of 3 rows: no rotation, scale 1, shift 3
  h <- fmreg(a, wp7fm(0, 1, dr = 3))
  expect_lt(abs(h$angle), 1)
  expect_lt(abs(h$scale - 1), 0.01)
  expect_equal(unname(h$shift), c(3, 0))
})

test_that("fmreg refuses mismatched images and bad grids", {
  a <- matrix(runif(64), 8)
  expect_error(fmreg(a, a[, 1:7]), "same size")
  expect_error(fmreg(a, a, na = 100), "power of 2")
})
