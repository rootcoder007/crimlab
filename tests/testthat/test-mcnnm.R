# mcnnm(): the optimality conditions of the penalised problem checked on
# the returned fit, the two-way fixed-effects imputation by lm() at a
# large penalty, recovery of a known effect, invariance, the refusals.

mcdat <- function(nu = 30, nt = 15, seed = 2, eff = 2) {
  set.seed(seed)
  l <- tcrossprod(matrix(rnorm(nu * 2), nu), matrix(rnorm(nt * 2), nt))
  p <- expand.grid(unit = seq_len(nu), time = seq_len(nt))
  p$trt <- as.numeric(p$unit <= 6 & p$time > 10)
  p$y <- l[cbind(p$unit, p$time)] + p$unit / 5 + sin(p$time) +
    eff * p$trt + rnorm(nrow(p), sd = 0.1)
  p
}

test_that("mcnnm: the fit solves the penalised problem", {
  p <- mcdat()
  lam <- 0.02
  f <- mcnnm(p$y, p$unit, p$time, p$trt, lam = lam, tol = 1e-12,
             maxit = 20000)
  expect_true(f$conv)
  y <- matrix(p$y, 30)
  o <- matrix(p$trt == 0, 30)
  r <- (y - f$y0) * o
  # the unit and time effects: residuals sum to 0 in every row and column
  expect_lt(max(abs(rowSums(r))), 1e-7)
  expect_lt(max(abs(colSums(r))), 1e-7)
  # L: (2 / |O|) P_O(residual) is a subgradient of lam ||L||_*
  g <- 2 * r / sum(o)
  s <- svd(f$l)
  k <- s$d > 1e-8
  expect_identical(sum(k), f$rank)
  u <- s$u[, k, drop = FALSE]
  v <- s$v[, k, drop = FALSE]
  expect_equal(crossprod(u, g %*% v), diag(lam, sum(k)), tolerance = 1e-6)
  w <- g - lam * u %*% t(v)
  expect_lte(svd(w, 0, 0)$d[1], lam * (1 + 1e-6))
  expect_equal(f$y0, f$l + outer(f$unit, f$time, "+"),
               tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(sum(f$time), 0, tolerance = 1e-12)
  # the effects of the treated cells
  tr <- p[p$trt == 1, ]
  tr <- tr[order(tr$unit, tr$time), ]
  expect_equal(f$eff$y, tr$y, tolerance = testthat_tolerance())
  expect_equal(f$eff$eff, tr$y - f$y0[cbind(tr$unit, tr$time)],
      tolerance = testthat_tolerance())
  expect_equal(f$att, mean(f$eff$eff), tolerance = testthat_tolerance())
})

test_that("mcnnm: a large penalty is two-way fixed effects", {
  p <- mcdat(12, 14, seed = 3)
  f <- mcnnm(p$y, p$unit, p$time, p$trt, lam = 1e6, tol = 1e-13,
             maxit = 1e5)
  expect_identical(f$rank, 0L)
  c0 <- p[p$trt == 0, ]
  m <- lm(y ~ factor(unit) + factor(time), data = c0)
  tr <- p[p$trt == 1, ]
  tr <- tr[order(tr$unit, tr$time), ]
  expect_equal(f$eff$y0, unname(predict(m, tr)), tolerance = 1e-8)
})

test_that("mcnnm: cross-validation recovers a known effect", {
  p <- mcdat(40, 20, seed = 5)
  p$trt <- as.numeric(p$unit <= 6 & p$time > 15)
  p$y <- p$y - 2 * (p$unit <= 6 & p$time > 10) + 2 * p$trt
  f <- mcnnm(p$y, p$unit, p$time, p$trt, nlam = 6, nfold = 3,
             tol = 1e-6)
  expect_equal(f$att, 2, tolerance = 0.05)
  expect_identical(nrow(f$cv), 6L)
  expect_equal(f$lam, f$cv$lam[which.min(f$cv$rmse)],
      tolerance = testthat_tolerance())
  # the RMSE of the chosen penalty beats fixed effects alone (the first)
  expect_lt(min(f$cv$rmse), f$cv$rmse[1])
  # the order of the rows does not matter; R's random state is kept
  set.seed(7)
  s <- .Random.seed
  o <- sample(nrow(p))
  set.seed(7)
  g <- mcnnm(p$y[o], p$unit[o], p$time[o], p$trt[o], nlam = 6,
             nfold = 3, tol = 1e-6)
  expect_identical(.Random.seed, s)
  expect_equal(g$att, f$att, tolerance = 1e-9)
  expect_equal(g$cv, f$cv, tolerance = 1e-9)
  expect_output(print(f), "mcnnm: matrix completion, 40 units, 20 times")
  # labels for units and times, an absent cell
  q <- p[-1, ]
  q$unit <- paste0("u", q$unit)
  h <- mcnnm(q$y, q$unit, q$time, q$trt, lam = f$lam, tol = 1e-6)
  expect_true(is.finite(h$y0["u1", "1"]))
})

test_that("mcnnm: refusals", {
  p <- mcdat(8, 12)
  expect_error(mcnnm(p$y, p$unit, p$time, p$trt + 2), "`trt` must be 0")
  expect_error(mcnnm(p$y, p$unit, p$time, 0), "no row is treated")
  t2 <- p$trt
  t2[p$unit == 1] <- 1
  expect_error(mcnnm(p$y, p$unit, p$time, t2),
               "unit `1` has no untreated period")
  t3 <- p$trt
  t3[p$time == 2] <- 1
  expect_error(mcnnm(p$y, p$unit, p$time, t3),
               "time `2` has no untreated unit")
  expect_error(mcnnm(c(p$y, 1), c(p$unit, 1), c(p$time, 1),
                     c(p$trt, 0)), "appears twice")
  expect_error(mcnnm(p$y, p$unit[-1], p$time, p$trt), "one value per")
  expect_error(mcnnm(p$y, p$unit, p$time, p$trt, lam = -1), "`lam`")
  expect_error(mcnnm(p$y, p$unit, p$time, p$trt, nfold = 1), "`nfold`")
  expect_warning(mcnnm(p$y, p$unit, p$time, p$trt, lam = 0.01, maxit = 1),
                 "no convergence")
})
