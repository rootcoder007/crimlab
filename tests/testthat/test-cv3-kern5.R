test_that("gtwreg measures great-circle distances with lonlat", {
  set.seed(3)
  d <- expand.grid(u = seq(-79.6, -79.2, length.out = 5),
                   v = seq(43.6, 43.8, length.out = 4))
  n <- nrow(d)
  x <- cbind(x = rnorm(n))
  y <- 1 + 0.5 * x[, 1L] + rnorm(n, sd = 0.2)
  r <- gtwreg(y, x, d$u, d$v, h = 100, lonlat = TRUE)
  # a bandwidth far wider than the area gives nearly the global fit
  g <- stats::lm.fit(cbind(1, x), y)$coefficients
  expect_equal(unname(colMeans(r$coef)), unname(g), tolerance = 0.05)
})

test_that("kdsurf2 checks its weights and takes a square grid", {
  x <- cbind(c(1, 2, 3), c(1, 3, 2))
  x2 <- cbind(c(2, 2.5), c(2, 1.5))
  expect_error(kdsurf2(x, x2 = x2, h = 1, w = c(0, 0, 0)),
               "`w` must have a positive total")
  k <- kdsurf2(x, x2 = x2, h = 1, nx = 6, ny = NULL)
  expect_identical(length(k$x), length(k$y))
})
