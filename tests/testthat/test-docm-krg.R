# The formulas of the help pages of the geostatistics, computed literally
# from their definitions and compared with the functions.

dkin <- function() {
  set.seed(7)
  p <- cbind(x = runif(12), y = runif(12))
  list(p = p, v = sin(3 * p[, 1]) + p[, 2] + rnorm(12, sd = 0.1))
}

dcov <- function(h, c0, c1, a) c1 * exp(-h / a) + c0 * (h == 0)

test_that("bkrig() is the covariance-form block kriging of its help", {
  k <- dkin()
  c0 <- 0.05
  c1 <- 0.95
  a <- 0.3
  lo <- c(0.1, 0.2)
  hi <- c(0.6, 0.5)
  # the centres of a 3 x 3 grid of equal cells (the midpoint rule)
  g <- expand.grid(lo[1] + (1:3 - 0.5) * (hi[1] - lo[1]) / 3,
                   lo[2] + (1:3 - 0.5) * (hi[2] - lo[2]) / 3)
  u <- as.matrix(g)
  n <- nrow(k$p)
  dd <- function(a1, b1) {
    sqrt(outer(a1[, 1], b1[, 1], "-")^2 + outer(a1[, 2], b1[, 2], "-")^2)
  }
  cm <- dcov(dd(k$p, k$p), c0, c1, a)
  cb <- rowMeans(dcov(dd(k$p, u), c0, c1, a))
  cbb <- mean(dcov(dd(u, u), c0, c1, a))
  s <- solve(rbind(cbind(cm, 1), c(rep(1, n), 0)), c(cb, 1))
  lam <- s[1:n]
  est <- sum(lam * k$v)
  se <- sqrt(max(cbb - sum(lam * cb) - s[n + 1], 0))
  b <- bkrig(k$p, v = k$v, blocks = list(rbind(lo, hi)), nq = 9,
             nugget = c0, sill = c0 + c1, range = a)
  expect_equal(b$est, est, tolerance = 1e-10)
  expect_equal(b$se, se, tolerance = 1e-10)
  # nq = 2 rounds to k = 1: the block is its centre, and the block
  # kriging of one point is the ordinary kriging of that point
  b1 <- bkrig(k$p, v = k$v, blocks = list(rbind(lo, hi)), nq = 2,
              nugget = c0, sill = c0 + c1, range = a)
  b2 <- bkrig(k$p, v = k$v, blocks = list(rbind((lo + hi) / 2)),
              nugget = c0, sill = c0 + c1, range = a)
  expect_equal(b1, b2, tolerance = 1e-12)
  s0 <- solve(rbind(cbind(cm, 1), c(rep(1, n), 0)),
              c(dcov(dd(k$p, rbind((lo + hi) / 2)), c0, c1, a), 1))
  expect_equal(b1$est, sum(s0[1:n] * k$v), tolerance = 1e-10)
})

test_that("krigcv() residuals and summaries are those of its help", {
  k <- dkin()
  n <- nrow(k$p)
  d <- as.matrix(dist(k$p))
  cm <- dcov(d, 0.1, 0.9, 0.25)
  r <- vapply(seq_len(n), function(i) {
    s <- solve(rbind(cbind(cm[-i, -i], 1), c(rep(1, n - 1), 0)),
               c(cm[-i, i], 1))
    k$v[i] - sum(s[seq_len(n - 1)] * k$v[-i])
  }, 0)
  cv <- krigcv(k$p, v = k$v, nugget = 0.1, sill = 1, range = 0.25)
  expect_equal(cv$resid, r, tolerance = 1e-10)
  expect_equal(cv$mspe, mean(r^2), tolerance = 1e-12)
  expect_equal(cv$rmspe, sqrt(mean(r^2)), tolerance = 1e-12)
  expect_equal(cv$mae, mean(abs(r)), tolerance = 1e-12)
})

test_that("trsurf() is least squares on the monomials of its help", {
  k <- dkin()
  x <- k$p[, 1]
  y <- k$p[, 2]
  f <- cbind(1, x, y, x^2, y^2, x * y, x^3, y^3, x^2 * y, x * y^2)
  b <- solve(crossprod(f), crossprod(f, k$v))
  e <- k$v - f %*% b
  s2 <- sum(e^2) / (12 - 10)
  t3 <- trsurf(k$p, v = k$v, order = 3)
  expect_equal(unname(t3$coef), unname(drop(b)), tolerance = 1e-8)
  expect_equal(unname(t3$se), unname(sqrt(s2 * diag(solve(crossprod(f))))),
               tolerance = 1e-8)
  expect_equal(t3$r2, 1 - sum(e^2) / sum((k$v - mean(k$v))^2),
               tolerance = 1e-10)
  expect_identical(names(t3$coef),
                   c("1", "x", "y", "x2", "y2", "xy", "x3", "y3", "x2y",
                     "xy2"))
})

# GLS on the correlation matrix r: beta, Q, (Z' r^-1 Z)^-1, log-determinants
dgls <- function(r, z, v) {
  ri <- solve(r)
  a <- t(z) %*% ri %*% z
  b <- solve(a, t(z) %*% ri %*% v)
  e <- v - z %*% b
  list(b = drop(b), q = drop(t(e) %*% ri %*% e), ai = solve(a),
       ld = determinant(r)$modulus[1], lda = determinant(a)$modulus[1])
}

test_that("sglmx() maximises the profile likelihood of its help", {
  set.seed(3)
  p <- cbind(runif(25), runif(25))
  z <- cbind(1, p[, 1])
  v <- drop(1 + 2 * p[, 1] + t(chol(exp(-as.matrix(dist(p)) / 0.2))) %*%
              rnorm(25))
  d <- as.matrix(dist(p))
  n <- 25
  nll <- function(lp) {
    g <- dgls(exp(-d / exp(lp)) + diag(1e-8, n), z, v)
    0.5 * (n * log(2 * pi * g$q / n) + g$ld + n)
  }
  hm <- max(d)
  o <- optimize(nll, c(log(max(hm / 100, 1e-3)), log(max(3 * hm, 1))))
  s <- sglmx(v, z, p)
  expect_equal(log(s$phi), o$minimum, tolerance = 1e-6)
  g <- dgls(exp(-d / s$phi) + diag(1e-8, n), z, v)
  expect_equal(unname(s$coef), g$b, tolerance = 1e-8)
  expect_equal(s$sigma2, g$q / (n - 2), tolerance = 1e-8)
  expect_equal(unname(s$se), sqrt(g$q / (n - 2) * diag(g$ai)),
               tolerance = 1e-8)
  expect_identical(s$tau2, 0)
})

test_that("smixm() minimises the restricted likelihood of its help", {
  set.seed(5)
  p <- cbind(runif(25), runif(25))
  z <- cbind(1, p[, 1])
  d <- as.matrix(dist(p))
  v <- drop(1 + 2 * p[, 1] + t(chol(exp(-d / 0.2) + diag(0.2, 25))) %*%
              rnorm(25))
  n <- 25
  nlr <- function(th) {
    g <- dgls(exp(-d / exp(th[1])) + diag(exp(th[2]), n), z, v)
    s2 <- g$q / (n - 2)
    0.5 * (g$ld + g$lda + (n - 2) * log(2 * pi * s2) + (n - 2))
  }
  o <- optim(c(log(max(max(d), 1) / 3), log(0.1)), nlr,
             control = list(reltol = 1e-6, maxit = 400))
  m <- smixm(v, z, p)
  expect_true(m$conv)
  expect_equal(c(log(m$phi), log(m$tau2 / m$sigma2)), o$par,
               tolerance = 1e-6)
  g <- dgls(exp(-d / m$phi) + diag(m$tau2 / m$sigma2, n), z, v)
  expect_equal(unname(m$coef), g$b, tolerance = 1e-8)
  expect_equal(m$sigma2, g$q / (n - 2), tolerance = 1e-8)
  expect_equal(unname(m$se), sqrt(m$sigma2 * diag(g$ai)), tolerance = 1e-8)
})

test_that("spsamp() first-draw probabilities are the weights of its help", {
  xy <- cbind(c(0, 1, 3, 3.5, 7), c(0, 2, 1, 1, 5))
  s <- spobj(data.frame(e = xy[, 1], n = xy[, 2]), c("e", "n"), 3857)
  d <- as.matrix(dist(xy))
  b <- median(d[d > 0])
  w <- rowSums(exp(-(d / b)^2))
  expect_equal(attr(spsamp(s, 2, seed = 1), "prob"), unname(w / sum(w)),
               tolerance = 1e-12)
})
