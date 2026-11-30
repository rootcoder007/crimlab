cmdat <- function() {
  set.seed(8)
  x <- round(runif(150), 2)
  list(x = x, y = rbinom(150, 8, plogis(-1 + 1.2 * x)))
}

# independent: the pmf summed to 300 terms, maximised by Nelder-Mead
cmref <- function(y, x, z = NULL) {
  nl <- function(t) {
    mu <- exp(t[1] + t[2] * x)
    nu <- rep(exp(if (is.null(z)) t[3] else t[3] + t[4] * z),
              length.out = length(y))
    -sum(vapply(seq_along(y), function(i) {
      k <- 0:100
      a <- nu[i] * (k * log(mu[i]) - lfactorial(k))
      nu[i] * (y[i] * log(mu[i]) - lfactorial(y[i])) -
        (max(a) + log(sum(exp(a - max(a)))))
    }, 0))
  }
  o <- optim(c(log(mean(y)), rep(0, if (is.null(z)) 2 else 3)), nl,
             control = list(reltol = 1e-14, maxit = 20000))
  o <- optim(o$par, nl, method = "BFGS",
             control = list(reltol = 1e-14, maxit = 1000))
  list(par = o$par, ll = -o$value)
}

test_that("cmpreg matches a direct maximisation of the COM-Poisson pmf", {
  d <- cmdat()
  r <- cmpreg(d$y, d$x)
  f <- cmref(d$y, d$x)
  expect_true(r$conv)
  expect_equal(r$loglik, f$ll, tolerance = 1e-8)
  expect_equal(r$coef$est, f$par, tolerance = 1e-4)
  expect_gt(r$nu[1], 1)  # binomial counts are under-dispersed
  # moments from the definition at the fit
  mu <- exp(r$coef$est[1] + r$coef$est[2] * d$x[1])
  k <- 0:100
  w <- exp(r$nu[1] * (k * log(mu) - lfactorial(k)))
  p <- w / sum(w)
  expect_equal(r$mean[1], sum(k * p), tolerance = 1e-10)
  expect_equal(r$var[1], sum(k^2 * p) - sum(k * p)^2, tolerance = 1e-10)
  expect_equal(r$aic, -2 * r$loglik + 6, tolerance = 1e-12)
})

test_that("cmpreg with shape covariates and over-dispersed counts", {
  set.seed(4)
  # size 3: over-dispersed with an interior maximum (at size 1.5 the fit
  # runs along the ridge nu -> 0 towards the geometric limit)
  x <- round(runif(120), 2)
  y <- rnbinom(120, mu = exp(1 + x), size = 3)
  r <- cmpreg(y, x, z = x)
  # the log-likelihood from the pmf summed to 3000 terms, and its gradient
  # by central differences: zero at the fit
  ll <- function(t) {
    mu <- exp(t[1] + t[2] * x)
    nu <- exp(t[3] + t[4] * x)
    k <- 0:3000
    sum(vapply(seq_along(y), function(i) {
      a <- nu[i] * (k * log(mu[i]) - lfactorial(k))
      nu[i] * (y[i] * log(mu[i]) - lfactorial(y[i])) -
        (max(a) + log(sum(exp(a - max(a)))))
    }, 0))
  }
  e <- r$coef$est
  expect_equal(r$loglik, ll(e), tolerance = 1e-10)
  gr <- vapply(1:4, function(j) {
    h <- replace(numeric(4), j, 1e-5)
    (ll(e + h) - ll(e - h)) / 2e-5
  }, 0)
  expect_lt(max(abs(gr)), 1e-3)
  expect_identical(r$coef$part, c("mu", "mu", "nu", "nu"))
  expect_true(all(cmpreg(y, x)$nu < 1))
})

test_that("cmpreg at nu = 1 data is near the Poisson glm", {
  set.seed(1)
  x <- runif(500)
  y <- rpois(500, exp(0.5 + x))
  r <- cmpreg(y, x)
  g <- glm(y ~ x, family = poisson)
  expect_equal(r$coef$est[1:2], unname(coef(g)), tolerance = 0.1)
  expect_lt(abs(r$coef$est[3]), 3 * r$coef$se[3] + 0.01)
})

test_that("cmpreg refusals and print", {
  expect_error(cmpreg(c(0, 0, 0)), "no events")
  expect_error(cmpreg(c(0, 1.5)), "whole numbers")
  expect_error(cmpreg(c(0, 1, 2), x = 1:2), "`x` must be numeric")
  expect_error(cmpreg(c(0, 1, 2), maxit = 0), "maxit")
  d <- cmdat()
  expect_output(print(cmpreg(d$y)), "Conway-Maxwell-Poisson")
})

test_that("cmpreg refuses a column that repeats the intercept", {
  set.seed(4)
  y <- rpois(40, 2)
  expect_error(cmpreg(y, cbind(rep(1, 40))),
               "column(s) x1 of the design: constant", fixed = TRUE)
  expect_error(cmpreg(y, rnorm(40), z = cbind(w = rep(2, 40))),
               "column(s) w of the design: constant", fixed = TRUE)
})
