# gmmubm(): one EM step against eq. 20.2-20.5 written out with dnorm(), the
# one-component fit against the sample mean and variance, the adaptation
# against eq. 20.6 and the score against eq. 20.7-20.8.

mixd <- function(x, w, mu, v) {
  # mixture density of the rows of x, diagonal covariances, by dnorm()
  rowSums(vapply(seq_along(w), function(k) {
    w[k] * apply(x, 1, function(r) prod(dnorm(r, mu[k, ], sqrt(v[k, ]))))
  }, numeric(nrow(x))))
}

set.seed(5)
bg <- rbind(matrix(rnorm(120, 0), 60), matrix(rnorm(120, 2.5), 60))
kn <- matrix(rnorm(40, 0.4), 20)
q <- matrix(rnorm(30, 0.3), 15)
i0 <- rbind(c(-0.5, 0.2), c(2, 3))

test_that("gmmubm one EM step equals eq. 20.2-20.5", {
  r <- suppressWarnings(gmmubm(bg, kn, q, g = 2, init = i0, maxit = 1,
                               vfl = 0))
  n <- nrow(bg)
  v0 <- apply(bg, 2, var) * (n - 1) / n
  w0 <- c(0.5, 0.5)
  num <- vapply(1:2, function(k) {
    w0[k] * apply(bg, 1, function(r) prod(dnorm(r, i0[k, ], sqrt(v0))))
  }, numeric(n))
  gam <- num / rowSums(num)
  for (k in 1:2) {
    mk <- colSums(gam[, k] * bg) / sum(gam[, k])
    vk <- colSums(gam[, k] * (bg - rep(mk, each = n))^2) / sum(gam[, k])
    expect_equal(r$ubm$mu[k, ], mk, tolerance = 1e-12)
    expect_equal(r$ubm$var[k, ], vk, tolerance = 1e-12)
    expect_equal(r$ubm$w[k], mean(gam[, k]), tolerance = 1e-12)
  }
  expect_false(r$conv)
  expect_warning(gmmubm(bg, kn, q, g = 2, init = i0, maxit = 1),
                 "gmmubm: EM did not converge in 1 iterations.", fixed = TRUE)
})

test_that("gmmubm adaptation and score equal eq. 20.6-20.8", {
  r <- gmmubm(bg, kn, q, g = 2, init = i0, tau = 8)
  expect_true(r$conv)
  u <- r$ubm
  num <- vapply(1:2, function(k) {
    sd <- sqrt(u$var[k, ])
    u$w[k] * apply(kn, 1, function(z) prod(dnorm(z, u$mu[k, ], sd)))
  }, numeric(nrow(kn)))
  gam <- num / rowSums(num)
  ng <- colSums(gam)
  al <- ng / (ng + 8)
  for (k in 1:2) {
    em <- colSums(gam[, k] * kn) / ng[k]
    expect_equal(r$mu[k, ], al[k] * em + (1 - al[k]) * u$mu[k, ],
                 tolerance = 1e-12)
  }
  expect_equal(r$alpha, al, tolerance = 1e-12)
  lam <- log(mixd(q, u$w, r$mu, u$var) / mixd(q, u$w, u$mu, u$var))
  expect_equal(r$llr, lam, tolerance = 1e-10)
  expect_equal(r$score, mean(lam), tolerance = 1e-10)
  expect_equal(r$loglik, mean(log(mixd(bg, u$w, u$mu, u$var))),
               tolerance = 1e-10)
  # tau = 0 with one component: the adapted mean is the known mean
  r1 <- gmmubm(bg, kn, q, g = 1, tau = 0)
  expect_equal(r1$mu[1, ], colMeans(kn), tolerance = 1e-12)
})

test_that("gmmubm with one component is the normal fit", {
  r <- gmmubm(bg, kn, q, g = 1)
  n <- nrow(bg)
  expect_equal(r$ubm$mu[1, ], colMeans(bg), tolerance = 1e-12)
  expect_equal(r$ubm$var[1, ], apply(bg, 2, var) * (n - 1) / n,
               tolerance = 1e-12)
  expect_identical(r$ubm$w, 1)
})

test_that("gmmubm log-likelihood does not decrease and seeds", {
  ll <- vapply(1:6, function(k) {
    suppressWarnings(gmmubm(bg, kn, q, g = 2, init = i0, maxit = k,
                            vfl = 0))$loglik
  }, 0)
  expect_true(all(diff(ll) >= -1e-12))
  set.seed(8)
  s0 <- .Random.seed
  a <- gmmubm(bg, kn, q, g = 3, seed = 2)
  expect_identical(.Random.seed, s0)
  expect_identical(gmmubm(bg, kn, q, g = 3, seed = 2), a)
  x1 <- matrix(c(1, 2, 3, 5, 8, 13), ncol = 1)
  expect_length(gmmubm(x1, x1, x1, g = 2, seed = 1)$llr, 6)
})

test_that("gmmubm refusals", {
  e <- function(m, ...) expect_error(gmmubm(...), m, fixed = TRUE)
  e("gmmubm: `kn` must have the 2 columns of `bg`.", bg, kn[, 1, drop = FALSE],
    q)
  e("gmmubm: `bg` must be a numeric matrix of finite values.",
    rbind(bg, NA), kn, q)
  e("gmmubm: a column of `bg` has no variation.", cbind(bg[, 1], 1),
    kn, q)
  e("gmmubm: `bg` must have at least `g` (3) distinct rows.",
    bg[c(1, 2, 1, 2), ], kn, q, g = 3)
  e("gmmubm: `init` must be a 2 by 2 numeric matrix.", bg, kn, q, g = 2,
    init = i0[1, , drop = FALSE])
  e("gmmubm: `vfl` must be below 1.", bg, kn, q, vfl = 1)
})
