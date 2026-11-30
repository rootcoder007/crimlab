# hdbang(grid =): the interpolated head-bang is kdsurf() of the smoothed
# values, by the kernel sum written out.

test_that("hdbang grid: kernel surface of the smoothed values", {
  g <- expand.grid(x = 1:5, y = 1:5)
  set.seed(2)
  v <- rpois(25, 10)
  v[13] <- 60
  s <- hdbang(g, v = v)
  r <- hdbang(g, v = v, grid = list(h = c(1, 1.5), nx = 6, ny = 4,
                                    win = c(0, 6, 0, 6)))
  expect_equal(r$v, s, tolerance = testthat_tolerance())
  expect_s3_class(r$surf, "kdsurf")
  u <- r$surf$x[3]
  w <- r$surf$y[2]
  ex <- sum(s * dnorm(u - g$x, sd = 1) * dnorm(w - g$y, sd = 1.5))
  expect_equal(r$surf$z[3, 2], ex, tolerance = 1e-12)
  expect_equal(hdbang(g, v = v, grid = NULL), s,
      tolerance = testthat_tolerance())
})

test_that("hdbang grid: refusals", {
  g <- expand.grid(x = 1:5, y = 1:5)
  v <- as.numeric(1:25)
  expect_error(hdbang(g, v = v, grid = 3), "list of h, win")
  expect_error(hdbang(g, v = v, grid = list(bw = 1)), "list of h, win")
  expect_error(hdbang(g, v = v, lonlat = TRUE, grid = list(h = 1)))
})
