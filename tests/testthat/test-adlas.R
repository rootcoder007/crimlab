# adlas(): the optimality (KKT) conditions, Zou's weights, glmnet's values
# (ref/adlas.txt), and the cross-validation folds computed in plain R.

kkt <- function(x, y, a0, b, lam, w) {
  r <- y - a0 - drop(x %*% b)
  g <- drop(crossprod(x, r)) / length(y)
  nz <- b != 0
  c(all(abs(g[nz] - lam * w[nz] * sign(b[nz])) < 1e-7),
    all(abs(g[!nz]) <= lam * w[!nz] + 1e-7), abs(mean(r)) < 1e-9)
}

test_that("Zou's weights and the optimality conditions on a path", {
  set.seed(5)
  x <- matrix(rnorm(200), 50)
  y <- 1 + 2 * x[, 1] - x[, 3] + rnorm(50)
  f <- adlas(x, y, nlam = 20, lmr = 0.01, fold = 0, tol = 1e-14)
  expect_output(print(f))
  b0 <- coef(lm(y ~ x))[-1]
  expect_equal(unname(f$w), unname(1 / abs(b0)), tolerance = 1e-10)
  expect_equal(f$lambda[1], max(abs(crossprod(scale(x, scale = FALSE),
                                               y - mean(y))) / 50 / f$w),
    tolerance = testthat_tolerance())
  expect_true(all(f$beta[, 1] == 0))
  for (k in c(5, 12, 20)) {
    expect_true(all(kkt(x, y, f$a0[k], f$beta[, k], f$lambda[k], f$w)))
  }
  expect_equal(f$df, colSums(f$beta != 0), tolerance = testthat_tolerance())
})

test_that("penalty factors: a zero keeps a column, glmnet agrees", {
  set.seed(6)
  x <- matrix(rnorm(240), 60)
  y <- x[, 1] + 0.5 * x[, 2] + rnorm(60)
  f <- adlas(x, y, pf = c(0, 1, 1, 2), lambda = c(0.5, 0.2, 0.05),
             fold = 0, tol = 1e-14)
  expect_true(all(f$beta[1, ] != 0))
  for (k in 1:3) {
    expect_true(all(kkt(x, y, f$a0[k], f$beta[, k], f$lambda[k],
                        c(0, 1, 1, 2))))
  }
  # glmnet(penalty.factor = w, standardize = FALSE) of glmnet at
  # 0.1 sum(w) / 4, stored in ref/adlas.txt by dev/ref/adlas.R
  h <- refget("adlas")
  expect_equal(c(sum(x), sum(y)), h$inp, tolerance = 1e-12,
               info = "inputs changed")
  w <- c(0.5, 1, 1, 2)
  g <- adlas(x, y, pf = w, lambda = 0.1, fold = 0, tol = 1e-14)
  expect_equal(unname(coef(g, 1)), h$coef, tolerance = 1e-6)
})

test_that("cross-validation folds and errors as defined", {
  old <- RNGkind()
  on.exit(do.call(RNGkind, as.list(old)))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(7)
  x <- matrix(rnorm(150), 50)
  y <- x[, 2] + rnorm(50)
  f <- adlas(x, y, nlam = 8, fold = 5, seed = 9, tol = 1e-14)
  set.seed(9)
  p <- sample.int(50)
  fo <- integer(50)
  fo[p] <- (seq_len(50) - 1) %% 5
  e <- vapply(0:4, function(k) {
    g <- adlas(x[fo != k, ], y[fo != k], init = f$init, lambda = f$lambda,
               fold = 0, tol = 1e-14)
    colMeans((y[fo == k] - (rep(g$a0, each = sum(fo == k)) +
                              x[fo == k, ] %*% g$beta))^2)
  }, FUN.VALUE = numeric(length(f$lambda)))
  expect_equal(f$cvm, rowMeans(e), tolerance = 1e-8)
  expect_equal(f$cvse, apply(e, 1, sd) / sqrt(5), tolerance = 1e-8)
  expect_equal(f$best[1], which.min(f$cvm), tolerance = testthat_tolerance())
  expect_equal(predict(f, x[1:2, ]), drop(cbind(1, x[1:2, ]) %*%
                                            coef(f)), tolerance = 1e-12)
})

test_that("refusals and methods", {
  x <- matrix(rnorm(40), 10)
  y <- rnorm(10)
  expect_error(adlas(x, y[-1]), "y")
  expect_error(adlas(x, y, pf = 1:3), "pf")
  expect_error(adlas(x, y, pf = c(-1, 1, 1, 1)), "pf")
  expect_error(adlas(x, y, lambda = c(1, 2)), "decreasing")
  expect_error(adlas(x, y, fold = 1), "fold")
  expect_error(adlas(cbind(x, x), y), "init")
  f <- adlas(x, y, fold = 0, nlam = 5)
  expect_error(coef(f, "min"), "fold")
  expect_length(coef(f, 5), 5L)
  expect_output(print(f), "5 penalties")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(f))
})
