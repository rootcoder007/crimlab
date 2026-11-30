test_that("pldalr reproduces the chapter's example (eq. 20.16): LR 2.4", {
  p <- pldalr(-1, -1.5, par = list(mu = 0, sw = 0.25, sb = 1))
  expect_output(print(p))
  expect_no_error(drw(plot(p)))
  expect_equal(round(p$lr, 1), 2.4)
  # by hand: bivariate normal with variances 1.25 and covariance 1
  S <- matrix(c(1.25, 1, 1, 1.25), 2)
  y <- c(-1, -1.5)
  num <- exp(-0.5 * drop(t(y) %*% solve(S) %*% y)) / (2 * pi * sqrt(det(S)))
  den <- dnorm(-1, 0, sqrt(1.25)) * dnorm(-1.5, 0, sqrt(1.25))
  expect_equal(p$lr, num / den, tolerance = 1e-12)
})

test_that("pldalr estimates and eq. 20.17 agree with plain R", {
  set.seed(31)
  spk <- rep(1:12, times = c(rep(3, 6), rep(5, 6)))
  x <- matrix(rnorm(24), 12)[spk, ] + matrix(rnorm(length(spk) * 2, sd = 0.6),
                                             ncol = 2)
  vq <- matrix(rnorm(6), 3)
  vk <- vq + matrix(rnorm(6, sd = 0.5), 3)
  p <- pldalr(vq, vk, x = x, spk = spk)
  gm <- rowsum(x, spk) / as.vector(table(spk))
  mu <- colMeans(gm)
  sw <- crossprod(x - gm[spk, ]) / (nrow(x) - 12)
  sb <- cov(gm)
  expect_equal(p$mu, unname(mu), tolerance = 1e-12)
  expect_equal(p$sw, unname(sw), tolerance = 1e-12)
  expect_equal(p$sb, unname(sb), tolerance = 1e-12)
  ldm <- function(y, m, S) {
    -0.5 * (length(y) * log(2 * pi) + log(det(S)) +
              drop(t(y - m) %*% solve(S) %*% (y - m)))
  }
  J <- rbind(cbind(sw + sb, sb), cbind(sb, sw + sb))
  ref <- vapply(1:3, function(i) {
    ldm(c(vq[i, ], vk[i, ]), c(mu, mu), J) - ldm(vq[i, ], mu, sw + sb) -
      ldm(vk[i, ], mu, sw + sb)
  }, 0)
  expect_equal(p$llr, ref, tolerance = 1e-10)
  expect_output(print(p), "3 pairs")
})

test_that("pldalr refuses inconsistent input", {
  expect_error(pldalr(1, 1:2, par = list(mu = 0, sw = 1, sb = 1)), "same size")
  expect_error(pldalr(1, 1), "or `par`")
  expect_error(pldalr(1, 1, par = list(mu = 0, sw = 1, sb = -2)),
               "positive definite")
  expect_error(pldalr(1, 1, x = cbind(1:3), spk = 1:3), "two rows")
})
