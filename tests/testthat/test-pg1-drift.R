# The formulas of the drift pages, from their definitions.

test_that("drftks: D and the asymptotic p of the page", {
  set.seed(25)
  x <- rnorm(60)
  y <- rnorm(50, 0.4)
  r <- drftks(x, y)
  v <- sort(unique(c(x, y)))
  d <- max(abs(ecdf(x)(v) - ecdf(y)(v)))
  expect_equal(r[["statistic"]], d, tolerance = 1e-14)
  t <- sqrt(60 * 50 / 110) * d
  k <- 1:100
  expect_equal(r[["p_value"]], 2 * sum((-1)^(k - 1) * exp(-2 * k^2 * t^2)),
               tolerance = 1e-10)
})

test_that("drftpsi: PSI and JS on the reference's quantile bins", {
  set.seed(26)
  x <- rnorm(300)
  y <- rnorm(200, 0.3)
  r <- drftpsi(x, y, bins = 5)
  cp <- unique(quantile(x, 0:5 / 5))
  cp <- cp[-c(1, length(cp))]
  b <- c(-Inf, cp, Inf)
  p <- as.vector(table(cut(x, b))) / 300
  q <- as.vector(table(cut(y, b))) / 200
  expect_equal(r[["psi"]], sum((p - q) * log(p / q)), tolerance = 1e-12)
  m <- (p + q) / 2
  expect_equal(r[["jsdiv"]], sum(p * log(p / m)) / 2 + sum(q * log(q / m)) / 2,
               tolerance = 1e-12)
})

test_that("drftchisq and drfthomog: Pearson's statistics", {
  o <- c(a = 30, b = 50, c = 20)
  e <- c(a = 0.25, b = 0.5, c = 0.25)
  r <- drftchisq(o, e)
  E <- 100 * e
  expect_equal(r[["statistic"]], sum((o - E)^2 / E), tolerance = 1e-14)
  x <- c(a = 40, b = 35, c = 25)
  y <- c(a = 30, b = 45, c = 25)
  h <- drfthomog(x, y)
  t <- rbind(x, y)
  ex <- outer(rowSums(t), colSums(t)) / sum(t)
  expect_equal(h[["statistic"]], sum((t - ex)^2 / ex), tolerance = 1e-12)
  expect_equal(h[["p_value"]], pchisq(sum((t - ex)^2 / ex), 2,
                                      lower.tail = FALSE), tolerance = 1e-12)
})
