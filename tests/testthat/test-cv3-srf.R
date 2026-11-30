X4 <- rbind(c(0, 0), c(5, 0), c(2, -1), c(3, 1))
D4 <- matrix(0, 4, 4)
D4[4, 1:3] <- D4[1:3, 4] <- c(5, 3, 2)

test_that("plot of srf3d draws a surface and returns it", {
  g <- seq(-2, 2, length.out = 6)
  s <- srf3d(g, g, outer(g, g, function(a, b) a^2 + b^2))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(plot(s), s)
  expect_identical(plot(s, main = "bowl"), s)
})

test_that("plot of smxsrf labels the pair surface and the smoothed one", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (e in c(0, 2)) {
    p <- smxsrf(X4, D4, k = 4, j = 1, eps = e, ngrid = 5)
    expect_silent(plot(p))
  }
  q <- smxsrf(X4, D4, k = 4, eps = 1, ngrid = 5)
  expect_silent(plot(q))
  r <- smxsrf(X4, D4, k = 4, eps = 1, ngrid = 5, root = TRUE)
  expect_silent(plot(r))
})

test_that("the surface plots refuse lists that are not their results", {
  f <- list(x = 1:2, y = 1:2, z = matrix(0, 2, 2), eps = 0)
  class(f) <- "smxsrf"
  expect_error(plot(f), "`x` must be a smxsrf\\(\\) result")
  h <- list(x = 1:2, y = 1:2, z = matrix(0, 2, 2))
  class(h) <- "shpsrf"
  expect_error(plot(h), "`x` must be a shpsrf\\(\\) result")
})

test_that("plot of smxcrv takes a title", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_silent(plot(smxcrv(n = 21), main = "curves"))
})
