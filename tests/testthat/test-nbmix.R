nmdat <- function() {
  set.seed(5)
  x <- round(runif(400), 3)
  g <- runif(400) < 0.4
  list(x = x, y = rnbinom(400, mu = ifelse(g, exp(3 + x), exp(0.2 + x)),
                          size = 3))
}

test_that("nbmix reaches a maximum of the mixture likelihood", {
  d <- nmdat()
  r <- nbmix(d$y, d$x)
  expect_output(print(r))
  expect_true(r$conv)
  b <- matrix(r$coef$est, 2)
  th <- r$theta$est
  w <- r$w$est
  ll <- function(b, th, w) {
    f <- vapply(1:2, function(j) {
      w[j] * dnbinom(d$y, mu = exp(b[1, j] + b[2, j] * d$x), size = th[j])
    }, FUN.VALUE = numeric(length(d$y)))
    sum(log(rowSums(f)))
  }
  expect_equal(r$loglik, ll(b, th, w), tolerance = 1e-10)
  # an independent maximisation (Nelder-Mead then BFGS on the plain
  # likelihood) from the true values finds the same maximum
  nl <- function(t) {
    -ll(matrix(t[1:4], 2), exp(t[5:6]), c(1, exp(t[7])) / (1 + exp(t[7])))
  }
  o <- optim(c(0.2, 1, 3, 1, log(3), log(3), log(0.4 / 0.6)), nl,
             control = list(maxit = 20000, reltol = 1e-14))
  o <- optim(o$par, nl, method = "BFGS", control = list(reltol = 1e-14))
  expect_equal(r$loglik, -o$value, tolerance = 1e-8)
  expect_equal(r$coef$est, o$par[1:4], tolerance = 1e-4)
  expect_equal(r$w$est[2], plogis(o$par[7]), tolerance = 1e-4)
  # the components are ordered by intercept and near the truth
  expect_lt(b[1, 1], b[1, 2])
  expect_equal(r$w$est[2], 0.4, tolerance = 0.15)
})

test_that("nbmix moments (eq. 3.11-3.12) and posteriors", {
  d <- nmdat()
  r <- nbmix(d$y, d$x)
  b <- matrix(r$coef$est, 2)
  th <- r$theta$est
  w <- r$w$est
  mu <- cbind(exp(b[1, 1] + b[2, 1] * d$x), exp(b[1, 2] + b[2, 2] * d$x))
  e <- drop(mu %*% w)
  expect_equal(r$mean, e, tolerance = 1e-10)
  expect_equal(r$var, e + drop(mu^2 %*% (w * (1 + 1 / th))) - e^2,
               tolerance = 1e-10)
  f <- vapply(1:2, function(j) {
    w[j] * dnbinom(d$y, mu = mu[, j], size = th[j])
  }, FUN.VALUE = numeric(length(d$y)))
  expect_equal(unname(r$post), unname(f / rowSums(f)), tolerance = 1e-10)
  expect_equal(r$bic, -2 * r$loglik + 7 * log(400), tolerance = 1e-12)
  # delta-method SE of the weight: w (1 - w) se(a_2) with K = 2
  expect_equal(r$w$se[2], w[2] * (1 - w[2]) * sqrt(r$cov[7, 7]),
               tolerance = 1e-10)
})

test_that("nbmix refusals and print", {
  d <- nmdat()
  expect_error(nbmix(d$y, k = 1), "`k` must be")
  expect_error(nbmix(1:9, k = 2), "`k` must be")
  expect_error(nbmix(c(0, 0, 0, 0)), "no events")
  expect_error(nbmix(d$y, x = 1:3), "`x` must be numeric")
  expect_output(print(nbmix(d$y, d$x)), "mixture of 2")
})

test_that("nbmix multiple starts recover a 3-component mixture", {
  set.seed(21)
  n <- 900
  x <- round(runif(n), 3)
  g <- sample(1:3, n, TRUE, c(0.5, 0.3, 0.2))
  b0 <- c(0, 3, 6)[g]
  y <- rnbinom(n, mu = exp(b0 + 0.5 * x), size = 4)
  r <- nbmix(y, x, k = 3, nstart = 8, seed = 3)
  expect_length(r$starts, 8)
  expect_equal(r$loglik, max(r$starts, na.rm = TRUE), tolerance = 1e-12)
  b <- matrix(r$coef$est, 2)
  expect_equal(b[1, ], c(0, 3, 6), tolerance = 0.05)
  expect_equal(b[2, ], rep(0.5, 3), tolerance = 0.5)
  expect_equal(r$w$est, c(0.5, 0.3, 0.2), tolerance = 0.1)
  expect_true(all(diff(b[1, ]) > 0))
  # the caller's random-number state is untouched
  set.seed(9)
  u <- runif(1)
  set.seed(9)
  nbmix(y, x, k = 3, nstart = 3, seed = 4)
  expect_identical(runif(1), u)
  expect_error(nbmix(y, x, nstart = 0), "`nstart` must be")
  expect_error(nbmix(y, x, seed = -1), "`seed` must be")
})

test_that("nbmix stops at the Poisson boundary", {
  set.seed(3)
  y <- c(rpois(200, 3), rpois(200, 15))
  expect_error(nbmix(y, k = 2),
               paste0("a component reaches the Poisson boundary ",
                      "\\(mu / theta < 1e-4\\)"))
})
