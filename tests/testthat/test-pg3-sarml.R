# Moran's I moments, bivariate I and spill() effects, by hand.

test_that("gmoran() moments are Cliff and Ord's; spill() is S_k", {
  set.seed(1)
  p <- cbind(x = runif(30), y = runif(30))
  w <- spwt(p, k = 4)
  n <- 30
  W <- matrix(0, n, n)
  W[cbind(w$i, w$j)] <- w$w
  x <- p[, 1] + rnorm(n, sd = 0.2)
  g <- gmoran(x, W)
  z <- x - mean(x)
  S0 <- sum(W)
  I <- n / S0 * sum(W * outer(z, z)) / sum(z^2)
  S1 <- sum((W + t(W))^2) / 2
  S2 <- sum((rowSums(W) + colSums(W))^2)
  E <- -1 / (n - 1)
  b2 <- n * sum(z^4) / sum(z^2)^2
  vn <- (n^2 * S1 - n * S2 + 3 * S0^2) / ((n^2 - 1) * S0^2) - E^2
  vr <- (n * ((n^2 - 3 * n + 3) * S1 - n * S2 + 3 * S0^2) -
           b2 * ((n^2 - n) * S1 - 2 * n * S2 + 6 * S0^2)) /
    ((n - 1) * (n - 2) * (n - 3) * S0^2) - E^2
  expect_equal(c(g$i, g$vn, g$vr), c(I, vn, vr), tolerance = 1e-10)
  y <- rnorm(n)
  zy <- y - mean(y)
  b <- bvmor(x, y, W)
  expect_equal(unname(b["i"]), n / S0 * sum(W * outer(z, zy)) /
                 sqrt(sum(z^2) * sum(zy^2)), tolerance = 1e-12)
  s <- spill(w = W, rho = 0.4, b = c(a = 0.1), th = 0.3)
  Sk <- solve(diag(n) - 0.4 * W) %*% (0.1 * diag(n) + 0.3 * W)
  expect_equal(c(s$direct, s$total), c(sum(diag(Sk)) / n, sum(Sk) / n),
               tolerance = 1e-10)
})
