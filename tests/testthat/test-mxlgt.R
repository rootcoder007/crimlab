mxdat <- function(n = 400) {
  set.seed(7)
  x1 <- round(rnorm(n), 3)
  x2 <- rbinom(n, 1, 0.4)
  b1 <- cbind(1.0 + 1.5 * rnorm(n), -0.5 + 1 * rnorm(n))
  v <- cbind(0, 0.5 + b1[, 1] * x1 + 0.5 * x2, -0.3 + b1[, 2] * x1 - 0.5 * x2)
  pr <- exp(v) / rowSums(exp(v))
  y <- apply(pr, 1, function(p) sample(c("a", "b", "c"), 1, prob = p))
  list(y = y, x = data.frame(x1 = x1, x2 = x2))
}

# Halton normals written out: prime base, elements 11.., unit blocks
halz <- function(n, rr, base) {
  k <- 10 + seq_len(n * rr)
  u <- vapply(k, function(m) {
    h <- 0
    f <- 1 / base
    while (m > 0) {
      h <- h + f * (m %% base)
      m <- m %/% base
      f <- f / base
    }
    h
  }, 0)
  matrix(qnorm(u), n, rr, byrow = TRUE)
}

# the simulated log-likelihood written out (x1 random in b and c)
mxnll <- function(t, y, x, z1, z2, ln = FALSE) {
  yi <- match(y, c("a", "b", "c"))
  pb <- 0
  for (r in seq_len(ncol(z1))) {
    bb <- t[2] + t[7] * z1[, r]
    bc <- t[5] + t[8] * z2[, r]
    if (ln) {
      bb <- exp(bb)
      bc <- exp(bc)
    }
    v <- cbind(0, t[1] + bb * x$x1 + t[3] * x$x2,
               t[4] + bc * x$x1 + t[6] * x$x2)
    pr <- exp(v) / rowSums(exp(v))
    pb <- pb + pr[cbind(seq_along(y), yi)]
  }
  -sum(log(pb / ncol(z1)))
}

test_that("mxlgt matches a direct maximisation of the simulated likelihood", {
  d <- mxdat()
  r <- mxlgt(d$y, d$x, rand = "x1", ndraw = 30)
  expect_true(r$conv)
  z1 <- halz(400, 30, 2)
  z2 <- halz(400, 30, 3)
  o <- optim(c(0.5, 1, 0.5, -0.3, -0.5, -0.5, 1.5, 1), mxnll, y = d$y,
             x = d$x, z1 = z1, z2 = z2,
             control = list(maxit = 30000, reltol = 1e-14))
  o <- optim(o$par, mxnll, y = d$y, x = d$x, z1 = z1, z2 = z2,
             method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
  expect_equal(r$loglik, -o$value, tolerance = 1e-8)
  expect_equal(r$coef$est, o$par, tolerance = 1e-4)
  expect_equal(r$coef$type, c("fixed", "mean", "fixed", "fixed", "mean",
                              "fixed", "sd", "sd"))
  expect_gt(r$loglik, r$llmnl)
  m <- r$coef$est[c(2, 5)]
  s <- abs(r$coef$est[7:8])
  expect_equal(r$dstat$pos, pnorm(m / s), tolerance = 1e-12)
  expect_equal(rowSums(r$prob), rep(1, 400), tolerance = 1e-12)
})

test_that("mxlgt lognormal coefficients and the Halton sequence", {
  d <- mxdat(300)
  x <- d$x
  x$x1 <- abs(x$x1)
  r <- mxlgt(d$y, x, rand = "x1", dist = "ln", ndraw = 20)
  t <- r$coef$est
  z1 <- halz(300, 20, 2)
  z2 <- halz(300, 20, 3)
  expect_equal(r$loglik, -mxnll(t, d$y, x, z1, z2, ln = TRUE),
               tolerance = 1e-10)
  mu <- t[c(2, 5)]
  s <- abs(t[7:8])
  expect_equal(r$dstat$mean, exp(mu + s^2 / 2), tolerance = 1e-12)
  expect_equal(r$dstat$sd, exp(mu + s^2 / 2) * sqrt(exp(s^2) - 1),
               tolerance = 1e-12)
  expect_equal(.mxhal(1:7, 2), c(1, 1, 3, 1, 5, 3, 7) / c(2, 4, 4, 8, 8, 8, 8))
  expect_equal(.mxhal(1:4, 3), c(1, 2, 1, 4) / c(3, 3, 9, 9))
})

test_that("mxlgt refusals and print", {
  d <- mxdat(200)
  expect_error(mxlgt(d$y, d$x, rand = "z"), "`rand` must")
  expect_error(mxlgt(d$y, d$x, rand = "x1", dist = "u"), "`dist` must")
  expect_error(mxlgt(d$y, d$x, rand = "x1", ndraw = 5), "`ndraw` must")
  expect_error(mxlgt(c("a", "b", "a"), 1:3, rand = "x1"), "3 categories")
  r <- mxlgt(d$y, d$x, rand = "x1", ndraw = 10)
  expect_output(print(r), "mixed logit")
})
