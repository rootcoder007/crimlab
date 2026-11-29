# The formulas of the fairdf() help page, computed from their definitions
# in plain R and compared with the function.

test_that("fairdf() gaps, Katz and Newcombe intervals, Gini and bas", {
  g <- rep(c("a", "b", "c"), c(40, 50, 30))
  p <- c(rep(1:0, c(20, 20)), rep(1:0, c(15, 35)), rep(1:0, c(6, 24)))
  r <- fairdf(p, g, nboot = 0)
  n <- c(40, 50, 30)
  x <- c(20, 15, 6)
  pp <- x / n
  z <- stats::qnorm(0.975)
  wil <- function(x, n) {
    q <- x / n
    m <- q + z^2 / (2 * n)
    h <- z * sqrt(q * (1 - q) / n + z^2 / (4 * n^2))
    c((m - h), (m + h)) / (1 + z^2 / n)
  }
  expect_identical(r$base, "a")
  expect_equal(r$tab$dp, pp - pp[1], tolerance = 1e-14)
  expect_equal(r$tab$di, pp / pp[1], tolerance = 1e-14)
  se <- sqrt(1 / x[2] - 1 / n[2] + 1 / x[1] - 1 / n[1])
  expect_equal(c(r$tab$dilo[2], r$tab$dihi[2]),
               exp(log(pp[2] / pp[1]) + c(-1, 1) * z * se),
               tolerance = 1e-12)
  w1 <- wil(x[2], n[2])
  w2 <- wil(x[1], n[1])
  dd <- pp[2] - pp[1]
  expect_equal(c(r$tab$dplo[2], r$tab$dphi[2]),
               c(dd - sqrt((pp[2] - w1[1])^2 + (w2[2] - pp[1])^2),
                 dd + sqrt((w1[2] - pp[2])^2 + (pp[1] - w2[1])^2)),
               tolerance = 1e-12)
  s <- sort(pp)
  gini <- 2 * sum(seq_along(s) * s) / (3 * sum(s)) - 4 / 3
  expect_equal(r$sum[["gini"]], gini, tolerance = 1e-14)
  dstar <- (pp - pp[1])[which.max(abs(pp - pp[1]))]
  expect_equal(r$sum[["dp"]], dstar, tolerance = 1e-14)
  expect_equal(r$sum[["bas"]], dstar * gini, tolerance = 1e-14)
  expect_equal(r$sum[["di"]], min(pp[2:3] / pp[1]), tolerance = 1e-14)
})
