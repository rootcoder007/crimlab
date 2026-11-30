zidat <- function() {
  set.seed(42)
  n <- 200
  x1 <- round(runif(n), 3)
  z1 <- round(runif(n), 3)
  y <- ifelse(runif(n) < plogis(-0.5 + z1), 0,
              rnbinom(n, mu = exp(0.3 + 0.8 * x1), size = 2))
  list(y = y, x = data.frame(x1 = x1), z = data.frame(z1 = z1))
}

test_that("zicnt reproduces pscl fits (values from pscl 1.5)", {
  d <- zidat()
  # pscl's zeroinfl / hurdle(y ~ x1 | z1, dist = ...), coef then SEs
  ref <- list(
    poisson.zi = c(0.510747, 0.634611, -0.152390, 1.259900,
                   0.178827, 0.277707, 0.305120, 0.563996, -253.952854),
    poisson.hurdle = c(0.456505, 0.717816, -0.057430, -1.180858,
                       0.193132, 0.294084, 0.276609, 0.526399,
                       -253.504406),
    negbin.zi = c(0.337005, 0.577511, -0.619573, 1.463318,
                  0.263692, 0.389557, 0.524759, 0.686817, -249.087391),
    negbin.hurdle = c(0.174152, 0.827365, -0.057432, -1.180855,
                      0.328606, 0.447997, 0.276609, 0.526399,
                      -248.387295)
  )
  for (k in names(ref)) {
    s <- strsplit(k, ".", fixed = TRUE)[[1]]
    r <- zicnt(d$y, d$x, d$z, dist = s[1], type = s[2])
    expect_true(r$conv)
    expect_equal(c(r$coef$est, r$coef$se, r$loglik), ref[[k]],
                 tolerance = 1e-4, label = k)
  }
  expect_equal(zicnt(d$y, d$x, d$z, dist = "negbin")$theta, 1.934225,
               tolerance = 1e-4)
  # zeroinfl(dist = "negbin") of pscl, stored in ref/zicnt.txt by
  # the generator dev/ref/zicnt.R
  m <- refget("zicnt")
  expect_equal(c(sum(d$y), sum(d$x$x1)), m$inp, tolerance = 1e-12,
               info = "inputs changed")
  r <- zicnt(d$y, d$x, d$z, dist = "negbin")
  expect_output(print(r))
  expect_equal(r$coef$est, m$est, tolerance = 1e-4)
})

test_that("zicnt log-likelihood, fitted zeros and means from the formulas", {
  d <- zidat()
  r <- zicnt(d$y, d$x, d$z, dist = "negbin", type = "zi")
  b <- r$coef$est
  mu <- exp(b[1] + b[2] * d$x$x1)
  pi <- plogis(b[3] + b[4] * d$z$z1)
  th <- r$theta
  f <- dnbinom(d$y, mu = mu, size = th)
  p0 <- pi + (1 - pi) * dnbinom(0, mu = mu, size = th)
  expect_equal(r$loglik, sum(log(ifelse(d$y == 0, p0, (1 - pi) * f))),
               tolerance = 1e-10)
  expect_equal(r$p0, p0, tolerance = 1e-10)
  expect_equal(r$mu, (1 - pi) * mu, tolerance = 1e-10)
  expect_equal(r$aic, -2 * r$loglik + 10, tolerance = 1e-12)
  h <- zicnt(d$y, d$x, d$z, dist = "poisson", type = "hurdle")
  b <- h$coef$est
  mu <- exp(b[1] + b[2] * d$x$x1)
  pp <- plogis(b[3] + b[4] * d$z$z1)
  l <- ifelse(d$y == 0, log(1 - pp),
              log(pp) + dpois(d$y, mu, log = TRUE) - log(1 - exp(-mu)))
  expect_equal(h$loglik, sum(l), tolerance = 1e-10)
  expect_equal(h$mu, pp * mu / (1 - exp(-mu)), tolerance = 1e-10)
  # the hurdle zero part is the logistic regression of y > 0 on z
  g <- glm(I(d$y > 0) ~ d$z$z1, family = binomial)
  expect_equal(b[3:4], unname(coef(g)), tolerance = 1e-5)
})

test_that("zicnt with exposure, no covariates and refusals", {
  d <- zidat()
  r <- zicnt(d$y, expo = rep(2, 200))
  r1 <- zicnt(d$y)
  expect_equal(r$coef$est[1], r1$coef$est[1] - log(2), tolerance = 1e-6)
  expect_identical(r$coef$term, c("(Intercept)", "(Intercept)"))
  expect_identical(zicnt(d$y, d$x$x1)$coef$term[2], "x1")
  expect_error(zicnt(c(1, 2, 3, 4)), "zeros and positive")
  expect_error(zicnt(c(0, 1.5, 2)), "whole numbers")
  expect_error(zicnt(d$y, z = 1:3), "`z` must be numeric")
  expect_error(zicnt(d$y, expo = rep(-1, 200)), "positive")
  expect_error(zicnt(d$y, level = 2), "level")
  expect_output(print(r), "zero-inflated poisson")
})
