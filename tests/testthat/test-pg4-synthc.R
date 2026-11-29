# synthc() and sdidx(): the gaps, fit summaries and the estimate from the
# weights they return, and the optimality of the synthetic weights.

test_that("synthc() weights solve the simplex least squares of its help", {
  set.seed(1)
  tt <- 12
  j <- 6
  f <- matrix(rnorm(tt * 2), tt)
  ld <- matrix(runif((j + 1) * 2), 2)
  y <- f %*% ld + matrix(rnorm(tt * (j + 1), 0, 0.1), tt)
  y[9:12, 1] <- y[9:12, 1] + 1
  d <- data.frame(u = rep(0:j, each = tt), t = rep(1:tt, j + 1),
                  y = c(y), first = rep(c(9, rep(0, j)), each = tt))
  r <- synthc(d$y, d$u, d$t, d$first, plac = FALSE)
  w <- r$weights$w
  y0 <- y[1:8, -1]
  g <- -2 * t(y0) %*% (y[1:8, 1] - y0 %*% w)
  # KKT on the simplex: equal gradient on the support, no smaller off it
  lam <- mean(g[w > 1e-8])
  expect_true(all(abs(g[w > 1e-8] - lam) < 1e-6 * (1 + abs(lam))))
  expect_true(all(g[w <= 1e-8] >= lam - 1e-6 * (1 + abs(lam))))
  gap <- y[, 1] - y[, -1] %*% w
  expect_equal(r$path$gap, drop(gap), tolerance = 1e-10)
  expect_equal(r$fit$rmspepre, sqrt(mean(gap[1:8]^2)), tolerance = 1e-10)
  expect_equal(r$fit$rmspepost, sqrt(mean(gap[9:12]^2)), tolerance = 1e-10)
})

test_that("sdidx() estimate is the weighted difference in differences", {
  set.seed(2)
  tt <- 10
  n <- 8
  y <- outer(1:tt, rnorm(n), "+") + matrix(rnorm(tt * n, 0, 0.2), tt)
  y[8:10, 1:2] <- y[8:10, 1:2] + 2
  d <- data.frame(u = rep(1:n, each = tt), t = rep(1:tt, n), y = c(y),
                  first = rep(c(8, 8, rep(0, n - 2)), each = tt))
  r <- sdidx(d$y, d$u, d$t, d$first, reps = 2, seed = 1)
  om <- r$unitw$w
  la <- r$timew$w
  tr <- rowMeans(y[, 1:2])
  co <- y[, -(1:2)]
  tau <- (mean(tr[8:10]) - sum(la * tr[1:7])) -
    (mean(co[8:10, ] %*% om) - sum(la * (co[1:7, ] %*% om)))
  expect_equal(r$est$est, tau, tolerance = 1e-10)
  expect_equal(sum(om), 1, tolerance = 1e-12)
  expect_equal(sum(la), 1, tolerance = 1e-12)
})
