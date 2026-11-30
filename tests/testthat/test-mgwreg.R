# mgwreg(): the backfitting fixed point, the one-covariate closed form and
# AICc, the operator C_j (by fits to unit vectors) for the standard errors,
# refusals.

mg_dat <- function(n = 30) {
  set.seed(6)
  u <- runif(n)
  v <- runif(n)
  x1 <- rnorm(n)
  list(u = u, v = v, x1 = x1, y = 1 + u + (1 + v) * x1 + rnorm(n, sd = 0.2))
}

mg_w <- function(u, v, i, b) {
  d <- sqrt((u - u[i])^2 + (v - v[i])^2)
  dk <- sort(d)[b]
  ifelse(d < dk, (1 - (d / dk)^2)^2, 0)
}

test_that("mgwreg: one covariate is the local weighted mean, AICc", {
  s <- mg_dat()
  r <- mgwreg(s$y, matrix(0, 30, 0), s$u, s$v)
  expect_no_error(drw(plot(r)))
  b <- r$bw[[1]]
  w <- vapply(1:30, function(i) mg_w(s$u, s$v, i, b), FUN.VALUE = numeric(30))
  bi <- colSums(w * s$y) / colSums(w)
  expect_equal(as.vector(r$coef), bi, tolerance = 1e-8)
  tr <- sum(1 / colSums(w))
  expect_equal(r$trs, tr, tolerance = 1e-8)
  rss <- sum((s$y - bi)^2)
  ac <- 30 * log(rss / 30) + 30 * log(2 * pi) + 30 * (30 + tr) / (28 - tr)
  expect_equal(r$aicc, ac, tolerance = 1e-8)
  expect_equal(r$enp[[1]], tr, tolerance = 1e-8)
})

test_that("mgwreg: at convergence each surface smooths its partial residual", {
  s <- mg_dat()
  r <- mgwreg(s$y, cbind(x1 = s$x1), s$u, s$v, bw = c(25, 12), tol = 1e-10,
              maxit = 3000)
  expect_true(r$conv)
  X <- cbind(1, s$x1)
  for (j in 1:2) {
    pr <- s$y - X[, -j] * r$coef[, -j]
    bj <- vapply(1:30, function(i) {
      w <- mg_w(s$u, s$v, i, r$bw[[j]])
      sum(w * X[, j] * pr) / sum(w * X[, j]^2)
    }, FUN.VALUE = 0)
    expect_equal(unname(r$coef[, j]), bj, tolerance = 1e-6)
  }
  expect_equal(r$fitted, rowSums(X * r$coef), tolerance = 1e-6)
  expect_equal(r$trs, sum(r$enp), tolerance = 1e-8)
  expect_equal(r$sigma2, r$rss / (30 - r$trs), tolerance = 1e-12)
})

test_that("mgwreg: standard errors from the operator of the fit", {
  s <- mg_dat(20)
  X <- cbind(x1 = s$x1)
  r <- mgwreg(s$y, X, s$u, s$v, bw = c(15, 8), tol = 1e-12, maxit = 5000)
  C1 <- vapply(1:20, function(k) {
    e <- replace(numeric(20), k, 1)
    suppressWarnings(mgwreg(e, X, s$u, s$v, bw = c(15, 8), tol = 1e-12,
                            maxit = 5000))$coef[, 2]
  }, FUN.VALUE = numeric(20))
  expect_equal(unname(r$coef[, 2]), as.vector(C1 %*% s$y), tolerance = 1e-6)
  expect_equal(unname(r$se[, 2]), sqrt(r$sigma2 * rowSums(C1^2)),
               tolerance = 1e-6)
})

test_that("mgwreg: scale of a covariate, refusals, plot", {
  s <- mg_dat()
  a <- mgwreg(s$y, cbind(x1 = s$x1), s$u, s$v, bw = c(20, 15))
  b <- mgwreg(s$y, cbind(x1 = 10 * s$x1), s$u, s$v, bw = c(20, 15))
  expect_equal(b$fitted, a$fitted, tolerance = 1e-6)
  expect_equal(unname(b$coef[, 2] * 10), unname(a$coef[, 2]),
               tolerance = 1e-6)
  expect_error(mgwreg(s$y, cbind(s$x1, 2 * s$x1), s$u, s$v), "collinear")
  expect_error(mgwreg(s$y[-1], cbind(s$x1), s$u, s$v), "one row per value")
  expect_error(mgwreg(s$y, cbind(s$x1), s$u, s$v, bw = c(5, 31)),
               "whole numbers")
  expect_error(mgwreg(s$y, cbind(s$x1), s$u, s$v, bw = 5), "one bandwidth")
  expect_error(mgwreg(s$y, cbind(a = letters[1:30]), s$u, s$v), "numeric")
  pdf(NULL)
  on.exit(dev.off())
  expect_no_error(plot(a))
})
