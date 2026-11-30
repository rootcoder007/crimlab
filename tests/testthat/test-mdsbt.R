# mdsbt() against the procedure done in plain R (sample.int, cmdscale and
# the Schonemann-Carroll transformation), gproc() against its definition.

sc70 <- function(X, Y) {
  Xc <- scale(X, scale = FALSE)
  Yc <- scale(Y, scale = FALSE)
  s <- svd(crossprod(Xc, Yc))
  tr <- s$v %*% t(s$u)
  d <- sum(diag(crossprod(Xc, Yc %*% tr))) / sum(Yc^2)
  sweep(d * Yc %*% tr, 2, colMeans(X), "+")
}

rmsd <- function(V) {
  k <- ncol(V)
  D <- matrix(0, k, k)
  for (i in 1:k) for (j in 1:k) D[i, j] <- sqrt(mean((V[, i] - V[, j])^2))
  D
}

test_that("mdsbt() is the bootstrap of Jacoby and Armstrong (2014)", {
  set.seed(5)
  V <- matrix(rnorm(200, rep(c(0, 1, 3, 4, 7), each = 40)), 40)
  b <- mdsbt(V, nboot = 25, seed = 11)
  D0 <- rmsd(V)
  expect_equal(b$D, D0, tolerance = 1e-12)
  X <- cmdscale(D0, 2)
  expect_equal(abs(b$est), abs(X), tolerance = 1e-8, ignore_attr = TRUE)
  set.seed(11)
  R <- array(0, c(25, 5, 2))
  for (p in 1:25) {
    i <- sample.int(40, 40, TRUE)
    R[p, , ] <- sc70(b$est, cmdscale(rmsd(V[i, ]), 2))
  }
  expect_equal(b$reps, R, tolerance = 1e-8)
  for (i in 1:5) {
    S <- cov(R[, i, ])
    expect_equal(b$cov[, , i], S, tolerance = 1e-10)
    m2 <- mahalanobis(R[, i, ], b$est[i, ], S)
    expect_equal(b$inside[i], mean(m2 <= qchisq(0.95, 2)),
        tolerance = testthat_tolerance())
  }
  expect_equal(b$crit, qchisq(0.95, 2), tolerance = 1e-10)
  expect_equal(b$se, sqrt(t(apply(R, 2, function(m) diag(cov(m))))),
               tolerance = 1e-10)
})

test_that("mdsbt() aligns away a reflection and other methods run", {
  set.seed(6)
  V <- matrix(rnorm(150, rep(c(0, 2, 5), each = 50)), 50)
  b <- mdsbt(V, ndim = 1, nboot = 10, diss = "abs")
  # in one dimension every replicate keeps the order of the full data
  expect_true(all(apply(b$reps[, , 1], 1, order) == order(b$est)))
  s <- mdsbt(matrix(rnorm(120), 20) + rep(1:6, each = 20), method = "smacof",
             nboot = 5)
  expect_equal(dim(s$reps), c(5L, 6L, 2L), tolerance = testthat_tolerance())
  expect_error(mdsbt(V, ndim = 3), "less than")
  expect_error(mdsbt(V, level = 1), "between 0 and 1")
  expect_error(mdsbt(V, diss = "x"), "one of")
})

test_that("gproc() fits similarity copies exactly", {
  set.seed(7)
  Z <- matrix(rnorm(20), 10)
  r <- function(a) matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2)
  X <- lapply(1:4, function(k) (0.5 + k) * Z %*% r(k) + k)
  X[[2]] <- X[[2]] %*% diag(c(1, -1))  # a reflection
  g <- gproc(X)
  expect_lt(g$rss, 1e-18)
  for (k in 1:4) {
    expect_equal(g$fitted[, , k], g$centroid, tolerance = 1e-9)
  }
  # the scale constraint of Commandeur (1991)
  a <- vapply(X, function(m) sum(scale(m, scale = FALSE)^2), 0)
  expect_equal(sum(g$scale^2 * a), sum(a), tolerance = 1e-10)
  # the centroid is Z up to a similarity transformation
  rat <- as.vector(dist(g$centroid) / dist(Z))
  expect_lt(diff(range(rat)), 1e-9 * mean(rat))
})

test_that("gproc() loss is its definition and falls", {
  set.seed(8)
  Z <- matrix(rnorm(30), 10)
  X <- lapply(1:3, function(k) Z + matrix(rnorm(30, sd = 0.3), 10))
  g <- gproc(X)
  fm <- g$fitted
  pairs <- 0
  for (k in 1:2) for (l in (k + 1):3) pairs <- pairs + sum((fm[, , k] -
                                                             fm[, , l])^2)
  expect_equal(g$gpa, pairs, tolerance = 1e-10)
  expect_equal(g$gpa, 3 * g$rss, tolerance = 1e-12)
  expect_equal(sum(g$rssk), g$rss, tolerance = 1e-12)
  # fitted = s_k X_k T_k after centring
  for (k in 1:3) {
    Xc <- scale(X[[k]], scale = FALSE)
    expect_equal(fm[, , k], g$scale[k] * Xc %*% g$rotation[, , k],
                 tolerance = 1e-10, ignore_attr = TRUE)
    expect_equal(crossprod(g$rotation[, , k]), diag(3), tolerance = 1e-10)
  }
  # no worse than the centred data as given
  C0 <- lapply(X, scale, scale = FALSE)
  m0 <- Reduce(`+`, C0) / 3
  expect_lt(g$rss, sum(vapply(C0, function(m) sum((m - m0)^2), 0)))
  A <- array(unlist(X), c(10, 3, 3))
  expect_equal(gproc(A)$gpa, g$gpa, tolerance = 1e-12)
  g1 <- gproc(X, scale = FALSE)
  expect_equal(g1$scale, rep(1, 3), tolerance = testthat_tolerance())
  expect_error(gproc(X[1]), "two configurations")
  expect_error(gproc(list(Z, Z[1:5, ])), "one size")
})
