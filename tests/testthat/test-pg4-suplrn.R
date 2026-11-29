# suplrn(): cross-fitted predictions, risks and the non-negative weights of
# its help, checked in R.

test_that("suplrn() oof, risk and NNLS weights are those of its help", {
  set.seed(1)
  n <- 60
  x <- matrix(rnorm(n * 3), n)
  y <- x[, 1] + 0.5 * x[, 2]^2 + rnorm(n, sd = 0.5)
  fd <- rep(1:4, length.out = n)
  w <- runif(n, 0.5, 2)
  s <- suplrn(x, y, lrns = c("glm", "ridge", "cart"), fold = fd, w = w,
              ntree = 20)
  for (k in 1:4) {
    tr <- fd != k
    f <- lm.wfit(cbind(1, x[tr, ]), y[tr], w[tr])
    expect_equal(unname(s$oof[!tr, "glm"]),
                 drop(cbind(1, x[!tr, ]) %*% f$coefficients),
                 tolerance = 1e-8)
  }
  z <- s$oof
  expect_equal(unname(s$risk), unname(colSums(w * (y - z)^2) / sum(w)),
               tolerance = 1e-10)
  expect_equal(sum(s$wt), 1, tolerance = 1e-12)
  expect_true(all(s$wt >= 0))
  # Karush-Kuhn-Tucker conditions of the weighted NNLS at the unscaled b
  b <- s$wt
  pr <- drop(z %*% b)
  sc <- sum(w * pr * y) / sum(w * pr^2)
  b <- b * sc
  g <- -2 * colSums(w * z * (y - drop(z %*% b)))
  tl <- 1e-6 * max(abs(colSums(w * z * y)))
  expect_true(all(abs(g[b > 0]) < tl))
  expect_true(all(g[b == 0] > -tl))
})
