# The formulas of the cnsamp, cntmix, cntreg and corr pages, from their
# definitions.

test_that("cnsamp: beta posterior, expected losses, nreq", {
  r <- cnsamp(18, 20, thr = 0.9, a = 1, b = 1, loss = c(2, 1))
  ph2 <- 1 - pbeta(0.9, 1 + 18, 1 + 2)
  expect_equal(unname(r$post["h2"]), ph2, tolerance = 1e-12)
  expect_equal(unname(r$el["d1"]), ph2 * 2, tolerance = 1e-12)
  expect_equal(unname(r$el["d2"]), (1 - ph2) * 1, tolerance = 1e-12)
  u <- cnsamp(0, 0, thr = 0.95, prob = 0.95)
  expect_equal(u$nreq, 58, tolerance = testthat_tolerance())
  m <- 0:200
  expect_equal(u$nreq, min(m[1 - 0.95^(m + 1) >= 0.95]),
      tolerance = testthat_tolerance())
})

test_that("cntreg: the Poisson fit is glm's; the overdispersion LR", {
  set.seed(14)
  g <- rep(c("a", "b", "c"), each = 20)
  e <- runif(60, 1, 5)
  y <- rnbinom(60, mu = e * c(a = 1, b = 2, c = 1.5)[g], size = 2)
  r <- cntreg(y, g, expo = e)
  f <- glm(y ~ g + offset(log(e)), family = poisson())
  pr <- r$coef[r$coef$fit == "pois", ]
  expect_equal(pr$est, unname(coef(f)), tolerance = 1e-7)
  expect_equal(pr$se, unname(sqrt(diag(vcov(f)))), tolerance = 1e-6)
  ft <- r$fit
  lr <- 2 * (ft$loglik[ft$fit == "nb"] - ft$loglik[ft$fit == "pois"])
  expect_equal(unname(r$lr), lr, tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("cntmix: Poisson with a normal intercept, Laplace likelihood", {
  set.seed(15)
  gp <- rep(1:8, each = 10)
  x <- data.frame(z = rnorm(80))
  y <- rpois(80, exp(0.3 + 0.4 * x$z + rnorm(8, 0, 0.5)[gp]))
  r <- cntmix(y, x, gp, fam = "poisson")
  b <- r$coef$est
  s <- r$sigma
  ll <- 0
  for (j in 1:8) {
    i <- gp == j
    eta <- b[1] + b[2] * x$z[i]
    f <- function(u) {
      sum(dpois(y[i], exp(eta + u), log = TRUE)) - u^2 / (2 * s^2)
    }
    u <- optimize(f, c(-10, 10), maximum = TRUE, tol = 1e-12)$maximum
    h <- -sum(exp(eta + u)) - 1 / s^2
    ll <- ll + f(u) - log(s^2) / 2 - log(-h) / 2
  }
  expect_equal(r$loglik, unname(ll), tolerance = 1e-6)
})

test_that("corr: incap, incapr, sellab, losbnd, sntbnd, hzdsel", {
  r <- incap(c(a = 2, b = 10), q = 0.1, s = 2, share = c(0.8, 0.2))
  lam <- c(2, 10)
  rt <- lam / (1 + lam * 0.1 * 2)
  expect_equal(r$rate[1:2], rt, tolerance = 1e-15)
  expect_equal(r$marg[1:2], lam^2 * 0.1 / ((1 + lam * 0.2) *
                                             (1 + lam * 0.1 * 3)),
               tolerance = 1e-15)
  expect_equal(r$prev[3], 1 - sum(c(0.8, 0.2) * rt) /
                 sum(c(0.8, 0.2) * lam), tolerance = 1e-15)
  ir <- incapr(c(5, 4, 3, 2, 1), t0 = 1, s = 2, r = 0.25)
  expect_equal(unname(ir[c("prev", "net", "upper", "lower", "later")]),
               c(7, 5.25, 8, 4, 5))
  y <- c(1, 0, 0, 1, NA, NA)
  rel <- c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE)
  rule <- c(TRUE, FALSE, TRUE, TRUE, TRUE, FALSE)
  s <- sellab(y, rel, rule)
  expect_equal(unname(s[c("lower", "upper", "width")]), c(2, 3, 1) / 4,
      tolerance = testthat_tolerance())
  l <- losbnd(c(2, 4, 6), c(10, 1))
  expect_equal(unname(l[c("lower", "bias")]), c(23 / 5, 2 / 5 * (5.5 - 4)),
      tolerance = testthat_tolerance())
  z <- c("a", "a", "b", "b", "b")
  sb <- sntbnd(c(1, 0, 1, 1, 0), z, treat = "b")
  expect_equal(sb$lower[1:2], c(0.5 * 0.4, (2 / 3) * 0.6),
      tolerance = testthat_tolerance())
  expect_equal(sb$upper[1:2], c(0.5 * 0.4 + 0.6, (2 / 3) * 0.6 + 0.4),
      tolerance = testthat_tolerance())
  hz <- hzdsel(0.3, 0.5, 0.1, c(0.5, 0.7), c(0.9, 0.9))
  sh <- 0.3 * c(0.5, 0.7) / (0.3 * c(0.5, 0.7) + 0.7 * 0.9)
  expect_equal(unname(hz[c("share0", "share1")]), sh, tolerance = 1e-15)
  expect_equal(unname(hz["ratio"]), (sh[2] * 0.5 + (1 - sh[2]) * 0.1) /
                 (sh[1] * 0.5 + (1 - sh[1]) * 0.1), tolerance = 1e-15)
})

test_that("cmpsc: a signature against a shifted copy of itself", {
  set.seed(16)
  a <- cumsum(rnorm(600))
  b <- c(rnorm(30), a)
  r <- cmpsc(a, b, len = 50)
  # b[t + 30] = a[t]: every basis segment is congruent at lag 30
  expect_equal(r$nseg, floor(600 / 50), tolerance = testthat_tolerance())
  expect_equal(r$pos, 30, tolerance = testthat_tolerance())
  expect_equal(r$score, r$nseg, tolerance = testthat_tolerance())
  expect_equal(r$scaled, 1, tolerance = testthat_tolerance())
})
