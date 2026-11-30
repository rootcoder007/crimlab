# gform(): the g-formula and g-estimation against Hernan and Robins's
# Table 2.2, glm()/lm(), the estimating equation and cbatt().

hl <- rep(c(0, 1), c(8, 12))
ha <- c(0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, rep(1, 9))
hy <- c(0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0)

test_that("Hernan and Robins Table 2.2: standardised risks 0.5 and 0.5", {
  r <- gform(hy, ha, hl, fam = "binom", int = TRUE, reps = 0)$res
  expect_equal(r$est, c(0.5, 0.5, 0, 1), tolerance = 1e-9)
  expect_identical(r$par, c("mu1", "mu0", "diff", "ratio"))
  expect_true(all(is.na(r$se)))
  # by hand: risks within L, weighted by Pr[L]
  m1 <- mean(hy[hl == 0 & ha == 1]) * 0.4 + mean(hy[hl == 1 & ha == 1]) * 0.6
  expect_equal(m1, 0.5)
  g <- gform(hy, ha, hl, fam = "gauss", int = TRUE, reps = 0)$res
  expect_equal(g$est, c(0.5, 0.5, 0), tolerance = 1e-12)
  # g-estimation: psi = 0 (propensities 1/2 and 3/4)
  e <- gform(hy, ha, hl, est = "gest", reps = 0)
  expect_output(print(e))
  expect_equal(e$res$est, c(0, 0), tolerance = 1e-9)
  expect_equal(unname(plogis(cumsum(e$coef))), c(0.5, 0.75), tolerance = 1e-9)
})

test_that("the outcome models equal glm() and lm()", {
  set.seed(11)
  x <- cbind(age = rnorm(200), prior = rpois(200, 2))
  d <- rbinom(200, 1, plogis(0.5 * x[, 1]))
  yb <- rbinom(200, 1, plogis(-1 + d + 0.4 * x[, 1] - 0.2 * x[, 2]))
  r <- gform(yb, d, x, fam = "binom", reps = 0)
  fb <- glm(yb ~ d + x, family = binomial)
  expect_equal(unname(r$coef), unname(coef(fb)), tolerance = 1e-8)
  expect_named(r$coef, c("(int)", "d", "age", "prior"))
  p1 <- mean(plogis(cbind(1, 1, x) %*% coef(fb)))
  p0 <- mean(plogis(cbind(1, 0, x) %*% coef(fb)))
  expect_equal(r$res$est, c(p1, p0, p1 - p0, p1 / p0), tolerance = 1e-8)
  yg <- 1 + 2 * d + x[, 1] + rnorm(200)
  g <- gform(yg, d, x, int = TRUE, reps = 0)
  fl <- lm(yg ~ d * x)
  b <- coef(fl)
  expect_equal(unname(g$coef), unname(b[c(1, 2, 3, 4, 5, 6)]),
               tolerance = 1e-10)
  # with all products, the linear g-formula is cbatt's g-computation
  cg <- cbatt(yg, d, x, est = "gcomp", reps = 2, seed = 1)$res$est
  expect_equal(g$res$est[3], cg, tolerance = 1e-10)
})

test_that("g-estimation solves its estimating equation", {
  set.seed(4)
  x <- cbind(v = rnorm(300), w = rnorm(300))
  d <- rbinom(300, 1, plogis(x[, 1] - 0.5 * x[, 2]))
  y <- 2 * d + 0.5 * d * x[, 1] + x[, 1] + x[, 2] + rnorm(300)
  e <- gform(y, d, x, est = "gest", int = TRUE, reps = 0)
  p <- fitted(glm(d ~ x, family = binomial))
  q <- cbind(1, x)
  ps <- e$res$est[1:3]
  h <- y - d * c(q %*% ps)
  expect_equal(c(crossprod(q, h * (d - p))), c(0, 0, 0), tolerance = 1e-7)
  expect_equal(e$res$est[4], mean(q %*% ps), tolerance = 1e-12)
  expect_identical(e$res$par, c("psi", "psi:v", "psi:w", "ate"))
  # one parameter: the closed form of Technical Point 14.2
  e1 <- gform(y, d, x, est = "gest", reps = 0)
  expect_equal(e1$res$est[1], sum(y * (d - p)) / sum(d * (d - p)),
               tolerance = 1e-8)
})

test_that("the bootstrap: draws from cunif(), refits, reproducible", {
  set.seed(8)
  x <- rnorm(40)
  d <- rbinom(40, 1, 0.5)
  y <- d + x + rnorm(40)
  r <- gform(y, d, x, reps = 30, seed = 5)
  u <- cunif(30 * 40, 5)
  bt2 <- vapply(1:30, function(b) {
    k <- floor(u[(b - 1) * 40 + 1:40] * 40) + 1
    unname(coef(lm(y[k] ~ d[k] + x[k]))[2])
  }, 0)
  expect_equal(r$res$se[3], sd(bt2), tolerance = 1e-8)
  z <- qnorm(0.975)
  expect_equal(r$res$lo[3], r$res$est[3] - z * r$res$se[3],
      tolerance = testthat_tolerance())
  expect_identical(r, gform(y, d, x, reps = 30, seed = 5))
  # a sample with one arm empty is refused and counted, not fatal
  d2 <- c(1, rep(0, 39))
  r2 <- gform(y, d2, x, reps = 20, seed = 2)
  expect_gt(r2$fail, 0)
})

test_that("refusals", {
  expect_error(gform(hy, ha, hl, fam = "binom", reps = 0, est = "x"), "est")
  expect_error(gform(hy + 1, ha, hl, fam = "binom", reps = 0), "0 and 1")
  expect_error(gform(hy, rep(1, 20), hl, reps = 0), "both arms")
  expect_error(gform(hy, ha * 2, hl, reps = 0), "both arms")
  expect_error(gform(hy, ha, hl[-1], reps = 0), "one row per unit")
  expect_error(gform(hy, ha, cbind(hl, hl), reps = 0), "collinear")
  expect_error(gform(c(NA, hy[-1]), ha, hl, reps = 0), "missing")
  # perfect separation of the treatment by x in g-estimation
  expect_error(gform(hy, ha, ha + 0.1 * hl, est = "gest", reps = 0),
               "separation|collinear")
  expect_error(gform(hy, ha, hl, reps = 1.5), "whole")
  expect_error(gform(hy, ha, hl, level = 1), "level")
  expect_output(print(gform(hy, ha, hl, reps = 0)), "g-formula")
})
