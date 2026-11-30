# The intrinsic estimator of the apcie() page from its definition: glm()
# with effect coding, then the projection off the null vector B0.

test_that("apcie: P0 b and P0 V P0 from an effect-coded Poisson glm", {
  set.seed(5)
  na <- 4
  np <- 3
  nc <- na + np - 1
  pop <- matrix(round(runif(na * np, 5e3, 2e4)), na)
  y <- matrix(rpois(na * np, pop * 0.01), na)
  d <- expand.grid(i = 1:na, j = 1:np)
  d$k <- d$j - d$i + na
  d$y <- y[cbind(d$i, d$j)]
  d$o <- log(pop[cbind(d$i, d$j)])
  ec <- function(v, m) {
    x <- matrix(0, length(v), m - 1)
    for (r in seq_along(v)) {
      if (v[r] < m) x[r, v[r]] <- 1 else x[r, ] <- -1
    }
    x
  }
  X <- cbind(1, ec(d$i, na), ec(d$j, np), ec(d$k, nc))
  g <- glm.fit(X, d$y, family = poisson(), offset = d$o,
               control = glm.control(epsilon = 1e-12, maxit = 100))
  b <- g$coefficients
  al <- is.na(b)
  expect_equal(sum(al), 1L, tolerance = testthat_tolerance())
  b[al] <- 0
  q <- ncol(X)
  V <- matrix(0, q, q)
  xr <- X[, !al]
  V[!al, !al] <- solve(crossprod(xr, xr * g$weights))
  B0 <- c(0, (1:(na - 1)) - (na + 1) / 2, -((1:(np - 1)) - (np + 1) / 2),
          (1:(nc - 1)) - (nc + 1) / 2)
  expect_equal(max(abs(X %*% B0)), 0, tolerance = testthat_tolerance())
  P <- diag(q) - tcrossprod(B0) / sum(B0^2)
  bi <- drop(P %*% b)
  Vi <- P %*% V %*% P
  # all levels: the last of each factor minus the sum of the others
  L <- diag(q)[1, , drop = FALSE]
  for (f in list(2:na, (na + 1):(na + np - 1), (na + np):q)) {
    L <- rbind(L, diag(q)[f, , drop = FALSE])
    z <- numeric(q)
    z[f] <- -1
    L <- rbind(L, z)
  }
  est <- unname(drop(L %*% bi))
  se <- unname(sqrt(diag(L %*% Vi %*% t(L))))
  r <- apcie(y, pop, level = 0.9)
  expect_equal(r$coef$est, est, tolerance = 1e-7)
  expect_equal(r$coef$se, se, tolerance = 1e-7)
  expect_equal(r$coef$lo, est - qnorm(0.95) * se, tolerance = 1e-7)
  expect_equal(unname(r$fit[["df"]]), na * np - (q - 1),
      tolerance = testthat_tolerance())
  expect_equal(unname(r$fit[["deviance"]]), g$deviance, tolerance = 1e-8)
})
