# The formulas of the cbatt, smdbal and evlx pages, from their
# definitions.

mkc <- function() {
  set.seed(11)
  n <- 120
  x <- data.frame(a = rnorm(n), b = runif(n))
  e <- plogis(-0.3 + 0.8 * x$a)
  d <- rbinom(n, 1, e)
  y <- 1 + 2 * d + x$a + rnorm(n)
  list(x = x, d = d, y = y, n = n)
}

test_that("cbatt: Hajek IPW with given propensities, and g-computation", {
  k <- mkc()
  e <- plogis(-0.3 + 0.8 * k$x$a)
  r <- cbatt(k$y, k$d, k$x, est = "ipw", ps = e, reps = 0)
  d <- k$d
  y <- k$y
  ex <- sum(d * y / e) / sum(d / e) - sum((1 - d) * y / (1 - e)) /
    sum((1 - d) / (1 - e))
  expect_equal(r$res$est, ex, tolerance = 1e-12)
  a <- (1 - e) / e
  ec <- sum(d * a * y) / sum(d * a) - mean(y[d == 0])
  rc <- cbatt(k$y, k$d, k$x, est = "ipw", tgt = "atc", ps = e, reps = 0)
  expect_equal(rc$res$est, ec, tolerance = 1e-12)
  g1 <- lm(y ~ a + b, data = cbind(k$x, y = y)[d == 1, ])
  g0 <- lm(y ~ a + b, data = cbind(k$x, y = y)[d == 0, ])
  gc <- mean(predict(g1, k$x) - predict(g0, k$x))
  rg <- cbatt(k$y, k$d, k$x, est = "gcomp", reps = 0)
  expect_equal(rg$res$est, gc, tolerance = 1e-10)
})

test_that("cbatt: entropy balancing weights match the treated means", {
  k <- mkc()
  r <- cbatt(k$y, k$d, k$x, est = "ebal", tgt = "att", reps = 0)
  w <- r$w
  c0 <- k$d == 0
  m1 <- colMeans(k$x[k$d == 1, ])
  m0 <- colSums(k$x[c0, ] * w[c0]) / sum(w[c0])
  expect_equal(unname(m0), unname(m1), tolerance = 1e-8)
  expect_equal(r$res$est, mean(k$y[k$d == 1]) - sum(k$y[c0] * w[c0]) /
                 sum(w[c0]), tolerance = 1e-10)
})

test_that("smdbal: SMD with the unweighted arm SDs", {
  k <- mkc()
  b <- smdbal(k$x, k$d)
  s <- function(v) {
    (mean(v[k$d == 1]) - mean(v[k$d == 0])) /
      sqrt((var(v[k$d == 1]) + var(v[k$d == 0])) / 2)
  }
  expect_equal(b$tab$smd, c(s(k$x$a), s(k$x$b)), tolerance = 1e-12)
  expect_equal(b$tab$vr, c(var(k$x$a[k$d == 1]) / var(k$x$a[k$d == 0]),
                           var(k$x$b[k$d == 1]) / var(k$x$b[k$d == 0])),
               tolerance = 1e-12)
})

test_that("evlx: RR + sqrt(RR (RR - 1)) and its conversions", {
  ev <- function(r) {
    r <- ifelse(r < 1, 1 / r, r)
    r + sqrt(r * (r - 1))
  }
  r <- evlx(2.5, 1.6, 3.9)
  expect_equal(r[["evalue"]], ev(2.5), tolerance = 1e-14, ignore_attr = TRUE)
  expect_equal(r[["evlim"]], ev(1.6), tolerance = 1e-14, ignore_attr = TRUE)
  o <- evlx(3, type = "or")
  expect_equal(o[["evalue"]], ev(sqrt(3)), tolerance = 1e-14,
               ignore_attr = TRUE)
  m <- evlx(0.4, type = "smd")
  expect_equal(m[["evalue"]], ev(exp(0.91 * 0.4)), tolerance = 1e-14,
               ignore_attr = TRUE)
})
