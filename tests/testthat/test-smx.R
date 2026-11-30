# smacf(cons =, p =, nstart =) and smunf(type =, pen =, xs =) against
# plain R computations of their definitions.

rstress <- function(X, D, p = 2) {
  d <- as.matrix(dist(X, method = "minkowski", p = p))
  sum(((D - d)^2)[upper.tri(D)])
}

test_that("smacf(nstart =) keeps the best of the starts drawn from seed", {
  set.seed(1)
  D <- as.matrix(dist(matrix(rnorm(24), 8)))^1.3
  f <- smacf(D, nstart = 3, seed = 9)
  set.seed(9)
  st <- vapply(1:3, function(k) {
    smacf(D, init = matrix(rnorm(16), 8))$stress
  }, 0)
  expect_equal(f$starts, st, tolerance = 1e-8)
  expect_equal(f$stress, min(st), tolerance = 1e-10)
  expect_equal(f$stress, rstress(f$coords, D), tolerance = 1e-10)
  expect_true(f$nlocal >= 1)
  expect_true(f$nlocal <= 3)
  # the default call is unchanged by the new arguments
  expect_identical(smacf(D)$coords, smacf(D, nstart = 1, p = 2)$coords)
})

test_that("smacf(cons =) is the constrained majorisation of section 10.3", {
  set.seed(2)
  E <- matrix(rnorm(30), 10)
  D <- as.matrix(dist(E %*% matrix(c(1, 0.5, -0.2, 0, 1, 0.7), 3) +
                        matrix(rnorm(20, sd = 0.2), 10)))
  f <- smacf(D, cons = E, maxit = 500, tol = 1e-12)
  # plain R: Guttman transform, then C = (E'VE)^-1 E'V Xbar
  n <- 10
  Ec <- scale(E, scale = FALSE)
  V <- n * diag(n) - 1
  set.seed(42)
  X <- Ec %*% qr.solve(Ec, matrix(rnorm(20), 10))
  for (k in 1:500) {
    d <- as.matrix(dist(X))
    B <- -D / ifelse(d > 0, d, Inf)
    diag(B) <- -rowSums(B)
    Xb <- B %*% X / n
    C <- solve(t(Ec) %*% V %*% Ec, t(Ec) %*% V %*% Xb)
    X <- Ec %*% C
  }
  expect_equal(f$coords, X, tolerance = 1e-6)
  expect_equal(f$C, C, tolerance = 1e-6)
  expect_equal(f$stress, rstress(X, D), tolerance = 1e-8)
  # eq. 10.2: raw stress = lack of model fit + lack of confirmation fit
  expect_equal(f$lackfit + f$lackcon, f$stress, tolerance = 1e-8)
  expect_gte(f$lackcon, 0)
  expect_error(smacf(D, cons = cbind(E, 1)), "column 4 is constant")
  expect_error(smacf(D, cons = E[1:5, ]), "10 rows")
})

test_that("smacf(p =) lowers Minkowski stress at every step", {
  set.seed(3)
  Z <- matrix(runif(20), 10)
  D <- as.matrix(dist(Z, method = "manhattan"))
  st <- vapply(1:6, function(k) smacf(D, p = 1.2, maxit = k)$stress, 0)
  expect_true(all(diff(st) <= 1e-12))
  f <- smacf(D, p = 1, nstart = 10, maxit = 1000, tol = 1e-12)
  expect_equal(f$stress, rstress(f$coords, D, 1), tolerance = 1e-10)
  # better in city-block stress than the Euclidean solution
  expect_lt(f$stress, rstress(smacf(D)$coords, D, 1))
  expect_equal(f$p, 1, tolerance = testthat_tolerance())
  # p > 2 and the dominance metric are fitted since refs2 (test-smacfp.R)
  expect_identical(smacf(D, p = 3)$p, 3)
  expect_identical(smacf(D, p = Inf)$p, Inf)
  expect_error(smacf(D, p = 0.5), "`p` must be one number of at least 1")
})

test_that("smunf(xs =) places respondents among fixed stimuli", {
  set.seed(4)
  zs <- matrix(rnorm(12), 6)
  xr <- matrix(rnorm(8), 4)
  D <- as.matrix(dist(rbind(xr, zs)))[1:4, 5:10]
  u <- smunf(D, xs = zs, maxit = 3000, tol = 1e-15)
  expect_equal(u$xs, zs, tolerance = testthat_tolerance())
  expect_equal(u$xr, xr, tolerance = 1e-5)
  expect_lt(u$stress, 1e-10)
  D[2, 3] <- NA
  expect_true(is.na(smunf(D, xs = zs)$dhat[2, 3]))
  expect_error(smunf(D, xs = zs[, 1, drop = FALSE]), "6 by 2")
})

test_that("smunf(pen =) is penalised interval unfolding", {
  set.seed(5)
  xr <- matrix(rnorm(20), 10)
  zs <- matrix(rnorm(10), 5)
  D <- 2 * as.matrix(dist(rbind(xr, zs)))[1:10, 11:15] + 3
  ps <- vapply(1:5, function(k) {
    smunf(D, type = "interval", pen = c(0.5, 0.5), maxit = k)$pstress
  }, 0)
  expect_true(all(diff(ps) <= 1e-12))
  u <- smunf(D, type = "interval", pen = c(0.5, 0.5))
  dh <- u$slope * D + u$int
  expect_equal(u$dhat, dh, tolerance = 1e-10, ignore_attr = TRUE)
  d <- as.matrix(dist(rbind(u$xr, u$xs)))[1:10, 11:15]
  dh <- unname(dh)
  sn <- sum((dh - d)^2) / sum(dh^2)
  nu <- sqrt(mean((dh - mean(dh))^2)) / mean(dh)
  expect_equal(u$nstress, sn, tolerance = 1e-10)
  expect_equal(u$nu, nu, tolerance = 1e-10)
  expect_equal(u$pstress, sn^0.5 * (1 + 0.5 / nu^2), tolerance = 1e-10)
  expect_equal(u$stress, sum((dh - d)^2), tolerance = 1e-10)
  expect_gte(min(dh), -1e-12)
  expect_error(smunf(D, pen = c(0.5, 0.5)), "interval")
  expect_error(smunf(D, type = "interval", pen = c(2, 0.5)), "lambda")
  expect_error(smunf(D, type = "x"), "one of")
})

test_that("smunf(type = \"ordinal\", cond = \"row\") is PREFSCAL-type", {
  set.seed(7)
  zt <- matrix(rnorm(12), 6)
  xt <- matrix(rnorm(10), 5)
  dt <- sqrt(outer(rowSums(xt^2), rowSums(zt^2), "+") - 2 * xt %*% t(zt))
  D <- exp(dt + matrix(rnorm(30, sd = 0.3), 5)) * (1:5)  # noisy, per row
  D[2, 3] <- D[2, 4]     # a tie in row 2
  # independent: the criterion of eq. 15.6 from the returned parts
  crit <- function(u, lam, om, rows) {
    d <- sqrt(outer(rowSums(u$xr^2), rowSums(u$xs^2), "+") -
                2 * u$xr %*% t(u$xs))
    h <- u$dhat
    sn <- sum((h - d)^2) / sum(h^2)
    v2 <- if (rows) {
      apply(h, 1, function(g) mean(g^2) / mean(g)^2 - 1)
    } else {
      mean(h^2) / mean(h)^2 - 1
    }
    c(sn = sn, ps = sn^lam * mean(1 + om / v2), nu = sqrt(v2))
  }
  u <- smunf(D, type = "ordinal", cond = "row", pen = c(0.5, 0.5),
             maxit = 500)
  cr <- crit(u, 0.5, 0.5, TRUE)
  expect_equal(u$nstress, unname(cr["sn"]), tolerance = 1e-8)
  expect_equal(u$pstress, unname(cr["ps"]), tolerance = 1e-8)
  expect_equal(u$nur, unname(cr[-(1:2)]), tolerance = 1e-8)
  # d-hats non-negative, monotone in delta within each row, ties shared
  expect_true(all(u$dhat >= 0))
  for (i in 1:5) {
    o <- order(D[i, ])
    expect_true(all(diff(u$dhat[i, o]) >= -1e-12))
  }
  expect_equal(u$dhat[2, 3], u$dhat[2, 4], tolerance = testthat_tolerance())
  expect_true(is.na(u$int))
  expect_true(is.na(u$slope))
  u1 <- smunf(D, type = "ordinal", cond = "row", pen = c(0.5, 0.5),
              maxit = 1)
  expect_lt(u$pstress, u1$pstress)
  # unconditional ordinal with the penalty of eq. 15.5
  m <- smunf(D, type = "ordinal", pen = c(0.5, 0.5), maxit = 500)
  cm <- crit(m, 0.5, 0.5, FALSE)
  expect_equal(m$pstress, unname(cm["ps"]), tolerance = 1e-8)
  expect_equal(m$nu, unname(cm["nu"]), tolerance = 1e-8)
  o <- order(D)
  expect_true(all(diff(m$dhat[o]) >= -1e-12))
  expect_null(m$nur)
  # without the penalty the criterion is normalised stress
  n0 <- smunf(D, type = "ordinal", maxit = 50)
  expect_true(is.na(n0$pstress))
  expect_equal(n0$nstress, unname(crit(n0, 1, 0, FALSE)["sn"]),
               tolerance = 1e-8)
  # refusals
  expect_error(smunf(D, type = "interval", cond = "row"), "needs `type")
  D2 <- D
  D2[3, ] <- 1
  expect_error(smunf(D2, type = "ordinal", cond = "row", pen = c(0.5, 0.5)),
               "row 3")
  expect_error(smunf(D, type = "ordinal", cond = "col"), "`cond`")
})
