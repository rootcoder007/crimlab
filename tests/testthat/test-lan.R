# goprob(), acatlg(), lmspd() and bayord() (R/lan.R). The references:
# a saturated model solved by hand (the fitted probabilities are the
# observed shares, the posterior under a flat prior a Dirichlet);
# nnet 7.3.20 multinom() for the adjacent-category fit (reltol = abstol
# = 1e-15); spdep 1.4.2 lm.morantest() and lm.RStests() for the spatial
# tests; posterior 1.7.0 rhat() and ess_bulk() for the diagnostics. Their
# constants were printed with sprintf("%.15g").

# one binary covariate, three levels: counts 20, 25, 15 at x = 0 and 8,
# 12, 20 at x = 1
lan0 <- data.frame(x = rep(0:1, c(60, 40)),
                   y = c(rep(1:3, c(20, 25, 15)), rep(1:3, c(8, 12, 20))))

lansim <- function(n, seed) {
  set.seed(seed)
  d <- data.frame(a = rbinom(n, 1, 0.4), b = rnorm(n))
  e1 <- 0.3 + 0.8 * d$a - 0.4 * d$b
  e2 <- -0.7 + 0.2 * d$a - 0.4 * d$b
  u <- runif(n)
  p1 <- 1 / (1 + exp(e1) + exp(e1 + e2))
  p3 <- exp(e1 + e2) * p1
  d$y <- 1 + (u > p1) + (u > 1 - p3)
  d
}

test_that("acatlg() of a saturated model gives the log ratios of counts", {
  r <- acatlg(lan0, "y", "x")
  expect_s3_class(r, "acatlg")
  expect_named(r, c("coef", "wald", "lr", "fit", "vcov", "lev", "n", "fam"))
  a <- log(c(25 / 20, 15 / 25))
  b <- log(c(12 / 8, 20 / 12)) - a
  expect_equal(r$coef$est, c(a, b), tolerance = 1e-10)
  expect_identical(r$coef$thr, rep(c("1|2", "2|3"), 2))
  expect_identical(r$coef$term, rep(c("(Intercept)", "x"), each = 2))
  va <- c(1 / 20 + 1 / 25, 1 / 25 + 1 / 15)
  vb <- va + c(1 / 8 + 1 / 12, 1 / 12 + 1 / 20)
  expect_equal(r$coef$se, sqrt(c(va, vb)), tolerance = 1e-9)
  # neighbouring log ratios share a count
  expect_equal(r$vcov[1, 2], -1 / 25, tolerance = 1e-9)
  ll <- sum(c(20, 25, 15) * log(c(20, 25, 15) / 60)) +
    sum(c(8, 12, 20) * log(c(8, 12, 20) / 40))
  expect_equal(r$fit[["loglik"]], ll, tolerance = 1e-12)
  expect_equal(r$fit[["aic"]], -2 * ll + 8, tolerance = 1e-12)
  expect_equal(r$fit[["bic"]], -2 * ll + log(100) * 4, tolerance = 1e-12)
  expect_identical(r$fit[["conv"]], 1)
  # the Wald test of equal slopes on one degree of freedom
  w <- (b[2] - b[1])^2 / (vb[1] + vb[2] - 2 * r$vcov[3, 4])
  expect_equal(r$wald$stat, w, tolerance = 1e-9)
  expect_identical(r$wald$df, 1)
  expect_identical(r$lr[["df"]], 1)
  r0 <- acatlg(lan0, "y", "x", par = "x")
  expect_equal(r$lr[["stat"]], 2 * (ll - r0$fit[["loglik"]]),
               tolerance = 1e-10)
  expect_true(is.na(r0$wald$stat))
  expect_true(is.na(r0$lr[["stat"]]))
  expect_identical(r0$coef$thr[3], "all")
})

test_that("acatlg() equals multinom() of nnet reparameterised", {
  d <- lansim(400, 11)
  r <- acatlg(d, "y", c("a", "b"))
  # rows: intercepts, then a and b by threshold
  ref <- c(0.502980473167651, -0.879710666735634, 0.639733883297613,
           0.370478380019044, -0.161267482316095, -0.559618235509051)
  expect_equal(r$coef$est, ref, tolerance = 1e-6)
  expect_equal(r$fit[["loglik"]], -398.571701083086, tolerance = 1e-9)
  expect_lt(abs(r$coef$z[1] - r$coef$est[1] / r$coef$se[1]), 1e-12)
  expect_equal(r$coef$p, 2 * stats::pnorm(-abs(r$coef$z)), tolerance = 1e-12)
  z <- stats::qnorm(0.95)
  r9 <- acatlg(d, "y", c("a", "b"), level = 0.9)
  expect_equal(r9$coef$hi, r9$coef$est + z * r9$coef$se, tolerance = 1e-12)
  # a text outcome with its levels given
  d$t <- c("lo", "mid", "hi")[d$y]
  rt <- acatlg(d, "t", c("a", "b"), lev = c("lo", "mid", "hi"))
  expect_equal(rt$coef$est, r$coef$est, tolerance = 1e-12)
  expect_identical(rt$lev, c("lo", "mid", "hi"))
  expect_identical(acatlg(d, "y", "a", maxit = 1)$fit[["conv"]], 0)
})

test_that("acatlg() refuses what it cannot fit", {
  expect_error(acatlg(1, "y", "x"), "acatlg: `data` must be a data frame")
  expect_error(acatlg(lan0, "z", "x"), "`y` names columns not in `data`")
  expect_error(acatlg(lan0, "y", "x", par = "w"), "`par` must name")
  expect_error(acatlg(lan0, "y", "x", level = 1), "strictly between")
  expect_error(acatlg(lan0, "y", "x", maxit = 0), "`maxit` must be")
  d <- lan0
  d$x2 <- 2 * d$x
  expect_error(acatlg(d, "y", c("x", "x2")),
               "acatlg: the information matrix is not positive definite")
  # level 3 never seen at x = 1: its slope has no finite estimate
  s <- data.frame(x = rep(0:1, each = 30), y = c(rep(1:3, 10), rep(1:2, 15)))
  # on the standardised column the steps run off to where the information
  # is singular: refused in the words of the help, not a slope of SE 1e6
  expect_error(acatlg(s, "y", "x"), "levels of `y` that the covariates")
})

test_that("goprob() gives the observed shares of a saturated model", {
  r <- acatlg(lan0, "y", "x")
  g <- goprob(r, data.frame(x = 0:1))
  expect_named(g, c("prob", "diff", "ratio"))
  p0 <- c(20, 25, 15) / 60
  p1 <- c(8, 12, 20) / 40
  expect_equal(g$prob$p, c(p0, p1), tolerance = 1e-10)
  v0 <- p0 * (1 - p0) / 60
  v1 <- p1 * (1 - p1) / 40
  expect_equal(g$prob$se, sqrt(c(v0, v1)), tolerance = 1e-8)
  expect_identical(g$prob$prof, rep(1:2, each = 3))
  expect_identical(g$prob$lev, rep(c("1", "2", "3"), 2))
  z <- stats::qnorm(0.975)
  expect_equal(g$diff$d, 100 * (p1 - p0), tolerance = 1e-8)
  expect_equal(g$diff$se, 100 * sqrt(v0 + v1), tolerance = 1e-8)
  expect_equal(g$diff$lo, g$diff$d - z * g$diff$se, tolerance = 1e-12)
  expect_equal(g$ratio$r, p1 / p0, tolerance = 1e-10)
  sl <- sqrt(v1 / p1^2 + v0 / p0^2)
  expect_equal(g$ratio$se, p1 / p0 * sl, tolerance = 1e-8)
  expect_equal(g$ratio$hi, p1 / p0 * exp(z * sl), tolerance = 1e-8)
  expect_identical(g$ratio$ref, rep(1L, 3))
  # against the second profile
  g2 <- goprob(r, data.frame(x = 0:1), ref = 2)
  expect_equal(g2$diff$d, -g$diff$d, tolerance = 1e-12)
  # one profile: nothing to compare
  g1 <- goprob(r, data.frame(x = 1))
  expect_identical(nrow(g1$diff), 0L)
  expect_identical(nrow(g1$ratio), 0L)
})

test_that("goprob() after gologt() is the cumulative model's", {
  d <- lansim(500, 4)
  f <- gologt(d, "y", c("a", "b"), par = "b")
  at <- data.frame(a = c(0, 1, 1), b = c(0, 0, 1))
  g <- goprob(f, at)
  cf <- f$coef$est
  lg <- function(t) 1 / (1 + exp(-t))
  e1 <- cf[1] + at$a * cf[3] + at$b * cf[5]
  e2 <- cf[2] + at$a * cf[4] + at$b * cf[5]
  p <- cbind(1 - lg(e1), lg(e1) - lg(e2), lg(e2))
  expect_equal(g$prob$p, as.vector(t(p)), tolerance = 1e-12)
  # the delta method against a central difference
  pf <- function(th) {
    e1 <- th[1] + at$a * th[3] + at$b * th[5]
    e2 <- th[2] + at$a * th[4] + at$b * th[5]
    as.vector(t(cbind(1 - lg(e1), lg(e1) - lg(e2), lg(e2))))
  }
  jm <- vapply(seq_along(cf), function(u) {
    h <- replace(numeric(5), u, 1e-6)
    (pf(cf + h) - pf(cf - h)) / 2e-6
  }, numeric(9))
  se <- sqrt(diag(jm %*% f$vcov %*% t(jm)))
  expect_equal(g$prob$se, se, tolerance = 1e-6)
  expect_true(all(g$prob$lo >= 0 & g$prob$hi <= 1))
})

test_that("goprob() after lgtreg() equals predict() of glm()", {
  set.seed(6)
  x <- cbind(u = rnorm(300), v = rnorm(300))
  y <- rbinom(300, 1, 1 / (1 + exp(-0.3 - x[, 1])))
  f <- lgtreg(x, y)
  g <- goprob(f, data.frame(u = c(0, 1), v = 0), x = x)
  m <- stats::glm(y ~ x, family = stats::binomial(), control =
                    stats::glm.control(epsilon = 1e-14, maxit = 100))
  nd <- data.frame(x = I(rbind(c(0, 0), c(1, 0))))
  pr <- stats::predict(m, nd, type = "response", se.fit = TRUE)
  expect_equal(g$prob$p[c(2, 4)], unname(pr$fit), tolerance = 1e-8)
  expect_equal(g$prob$se[c(2, 4)], unname(pr$se.fit), tolerance = 1e-6)
  expect_identical(g$prob$lev, c("0", "1", "0", "1"))
  expect_equal(goprob(f, data.frame(u = 0, v = 0), x = x[, 1:2])$prob$p,
               g$prob$p[1:2], tolerance = 1e-12)
})

test_that("goprob() simulates from the covariance, the same for a seed", {
  r <- acatlg(lan0, "y", "x")
  at <- data.frame(x = 0:1)
  a <- goprob(r, at, nsim = 4000, seed = 3)
  expect_identical(goprob(r, at, nsim = 4000, seed = 3), a)
  expect_false(identical(goprob(r, at, nsim = 4000, seed = 4), a))
  g <- goprob(r, at)
  # the point estimates stay the fit's; the spread is the delta method's
  expect_identical(a$prob$p, g$prob$p)
  expect_equal(a$prob$se, g$prob$se, tolerance = 0.08)
  expect_equal(a$diff$se, g$diff$se, tolerance = 0.08)
  expect_equal(a$ratio$lo, g$ratio$lo, tolerance = 0.05)
  expect_true(all(a$prob$lo < a$prob$p & a$prob$p < a$prob$hi))
  set.seed(1)
  expect_identical(nrow(goprob(r, at, nsim = 20)$prob), 6L)
  # a single profile
  expect_identical(nrow(goprob(r, at[1, , drop = FALSE], nsim = 5,
                               seed = 1)$diff), 0L)
})

test_that("goprob() refuses what it cannot use", {
  r <- acatlg(lan0, "y", "x")
  at <- data.frame(x = 0:1)
  m <- "goprob: `fit` must be a result of"
  expect_error(goprob(1, at), m)
  expect_error(goprob(list(coef = 1:2), at), m)
  b <- r
  b$vcov <- b$vcov[1:2, 1:2]
  expect_error(goprob(b, at), m)
  b <- r
  b$draws <- matrix(0, 3, 2)
  expect_error(goprob(b, at), m)
  b <- r
  b$lev <- c("1", "2")
  expect_error(goprob(b, at), m)
  set.seed(1)
  x <- matrix(rnorm(40), 20)
  f <- lgtreg(x, rbinom(20, 1, 0.5))
  expect_error(goprob(f, data.frame(x1 = 0, x2 = 0)), "`x` is needed")
  expect_error(goprob(f, data.frame(x1 = 0, x2 = 0), x = x[, 1]),
               "`x` must have the 2 columns of the fit")
  expect_error(goprob(f, data.frame(x1 = 0, x2 = 0), x = cbind(x[, 1], 0)),
               "the covariance of the fit is singular")
  expect_error(goprob(r, list(x = 1)), "`at` must be a data frame")
  expect_error(goprob(r, data.frame(z = 1)), "`at` has no column for x")
  expect_error(goprob(r, data.frame(x = "a")), "column `x` must be numeric")
  expect_error(goprob(r, at, ref = 3), "`ref` must be between 1 and 2")
  expect_error(goprob(r, at, level = 0), "strictly between")
  expect_error(goprob(r, at, nsim = 1), "`nsim` must be 0 or at least 2")
  expect_error(goprob(r, at, nsim = -1), "`nsim` must be between")
  expect_error(goprob(r, at, nsim = 5, seed = -1), "`seed` must be one")
  b <- r
  b$vcov[] <- 0
  expect_error(goprob(b, at, nsim = 5, seed = 1), "not positive definite")
})

test_that("lmspd() equals lm.morantest() and lm.RStests() of spdep", {
  set.seed(2)
  n <- 60
  p <- cbind(x = runif(n), y = runif(n))
  x <- cbind(rnorm(n), rnorm(n))
  y <- 1 + x[, 1] + 2 * p[, 1] + rnorm(n, sd = 0.3)
  w <- spwt(p, k = 4)
  r <- lmspd(y, x, w)
  expect_named(r, c("moran", "lm", "fit"))
  expect_equal(unname(r$moran[c("i", "e", "v", "z")]),
               c(0.758329922856426, -0.0153917219208201,
                 0.00682654907440433, 9.36449016909811), tolerance = 1e-10)
  expect_equal(r$moran[["p"]], stats::pnorm(-r$moran[["z"]]), tolerance = 1e-12)
  expect_equal(r$lm$stat, c(77.7551691582332, 48.8780752476996,
                            32.3652652923092, 3.48817138177556,
                            81.2433405400088), tolerance = 1e-10)
  expect_identical(r$lm$test, c("lmerr", "lmlag", "rlmerr", "rlmlag",
                                "sarma"))
  expect_equal(r$lm$p, stats::pchisq(r$lm$stat, c(1, 1, 1, 1, 2),
                                     lower.tail = FALSE), tolerance = 1e-12)
  # sarma is the robust lag test plus the error test
  expect_equal(r$lm$stat[5], r$lm$stat[4] + r$lm$stat[1], tolerance = 1e-12)
  expect_identical(r$fit[["k"]], 3)
  expect_identical(r$fit[["s0"]], 60)
  # the same weights as a matrix, as a listw and with x a data frame
  W <- matrix(0, n, n)
  W[cbind(w$i, w$j)] <- w$w
  expect_equal(lmspd(y, x, W), r, tolerance = 1e-12)
  nb <- lapply(seq_len(n), function(i) w$j[w$i == i])
  lw <- structure(list(neighbours = nb,
                       weights = lapply(nb, function(v) rep(0.25, 4))),
                  class = "listw")
  expect_equal(lmspd(y, as.data.frame(x), lw), r, tolerance = 1e-12)
})

test_that("lmspd() follows the published formulas on four areas", {
  # four areas on a line, binary contiguity, not standardised
  W <- matrix(0, 4, 4)
  W[cbind(1:3, 2:4)] <- 1
  W[cbind(2:4, 1:3)] <- 1
  y <- c(1, 3, 2, 5)
  x <- c(0.5, 1, 2, 2.5)
  X <- cbind(1, x)
  M <- diag(4) - X %*% solve(crossprod(X), t(X))
  e <- drop(M %*% y)
  n <- 4
  k <- 2
  s0 <- sum(W)
  tr <- function(a) sum(diag(a))
  mw <- M %*% W
  ei <- n / s0 * tr(mw) / (n - k)
  vi <- (n / s0)^2 * (tr(mw %*% M %*% t(W)) + tr(mw %*% mw) + tr(mw)^2) /
    ((n - k) * (n - k + 2)) - ei^2
  mi <- n / s0 * sum(e * (W %*% e)) / sum(e^2)
  r <- lmspd(y, x, W)
  expect_equal(unname(r$moran[c("i", "e", "v")]), c(mi, ei, vi),
               tolerance = 1e-12)
  s2 <- sum(e^2) / n
  tt <- tr(t(W) %*% W + W %*% W)
  de <- sum(e * (W %*% e)) / s2
  dl <- sum(e * (W %*% y)) / s2
  wxb <- W %*% (X %*% solve(crossprod(X), crossprod(X, y)))
  nj <- (sum(wxb * (M %*% wxb)) + tt * s2) / s2
  st <- c(de^2 / tt, dl^2 / nj, (de - tt * dl / nj)^2 / (tt - tt^2 / nj),
          (dl - de)^2 / (nj - tt), (dl - de)^2 / (nj - tt) + de^2 / tt)
  expect_equal(r$lm$stat, st, tolerance = 1e-10)
  # without an intercept
  r0 <- lmspd(y, cbind(1, x), W, int = FALSE)
  expect_equal(r0$lm$stat, st, tolerance = 1e-10)
})

test_that("lmspd() refuses what it cannot test", {
  W <- matrix(0, 4, 4)
  W[cbind(1:3, 2:4)] <- 1
  W[cbind(2:4, 1:3)] <- 1
  y <- c(1, 3, 2, 5)
  x <- c(0.5, 1, 2, 2.5)
  expect_error(lmspd("a", x, W), "lmspd: `y` must be numeric")
  expect_error(lmspd(y, x[-1], W), "`x` must have one row per value of `y`")
  expect_error(lmspd(y, cbind(x, x^2), W), "at least 5 units are needed")
  expect_error(lmspd(y, x, W, int = NA), "`int` must be TRUE or FALSE")
  expect_error(lmspd(y, cbind(x, 2 * x), W, int = FALSE),
               "the columns of `x` are collinear")
  expect_error(lmspd(1 + 2 * x, x, W), "the fit leaves no residual")
  expect_error(lmspd(y, x, W * 0), "`w` has no positive weight")
  expect_error(lmspd(y, x, diag(4)), "a unit cannot be its own neighbour")
  expect_error(lmspd(y, x, W[1:3, ]), "`w` must be a 4 x 4 matrix")
  expect_error(lmspd(y, x, replace(W, 2, NA)), "finite weights from 0")
  expect_error(lmspd(y, x, -W), "finite weights from 0")
  expect_error(lmspd(y, x, 1), "`w` must be the list spwt() returns",
               fixed = TRUE)
  s <- list(n = 4L, i = c(1L, 2L), j = c(2L, 1L), w = c(1, 1))
  expect_error(lmspd(y, x, replace(s, "n", 5L)), "`w` is for 5 units, not 4")
  s7 <- s
  s7$i <- c(1L, 7L)
  expect_error(lmspd(y, x, s7),
               "`w$i` and `w$j` must be unit numbers from 1 to 4",
               fixed = TRUE)
  expect_error(lmspd(y, x, list(n = 4L, i = c(1L, 1L), j = c(2L, 2L),
                                w = c(1, 1))),
               "`w` lists a pair of units twice")
  nb <- list(2L, c(1L, 3L), c(2L, 4L), 3L)
  wt <- lapply(nb, function(v) rep(1, length(v)))
  expect_equal(lmspd(y, x, list(neighbours = nb, weights = wt)),
               lmspd(y, x, W), tolerance = 1e-12)
  expect_error(lmspd(y, x, list(neighbours = nb[1:3], weights = wt)),
               "one row of neighbours and weights per unit")
  expect_error(lmspd(y, x, list(neighbours = replace(nb, 1, 1.5),
                                weights = wt)),
               "integer neighbour lists")
  expect_error(lmspd(y, x, list(neighbours = nb,
                                weights = replace(wt, 1, list(1:2)))),
               "one weight per neighbour")
  expect_error(lmspd(y, x, list(neighbours = replace(nb, 1, 9L),
                                weights = wt)),
               "a neighbour outside 1 to 4")
  # a unit with no neighbours (0 alone) is allowed
  nz <- replace(nb, 4, 0L)
  nz[[3]] <- 2L
  wz <- lapply(nz, function(v) rep(1, length(v)))
  expect_true(is.finite(lmspd(y, x, list(neighbours = nz,
                                         weights = wz))$moran[["i"]]))
})

test_that("bayord() under a flat prior gives the Dirichlet posterior", {
  b <- bayord(lan0, "y", "x", psd = Inf, chains = 2, iter = 1500,
              warm = 200, seed = 7)
  expect_s3_class(b, "bayord")
  expect_named(b, c("coef", "mode", "vcov", "lev", "n", "fit", "fam"))
  # log(p_{j+1} / p_j) with p ~ Dirichlet(counts): differences of digammas
  ea <- c(digamma(25) - digamma(20), digamma(15) - digamma(25))
  eb <- c(digamma(12) - digamma(8), digamma(20) - digamma(12)) - ea
  sa <- c(trigamma(25) + trigamma(20), trigamma(15) + trigamma(25))
  sb <- sa + c(trigamma(12) + trigamma(8), trigamma(20) + trigamma(12))
  mc <- 4 * b$coef$sd / sqrt(b$coef$ess)
  expect_true(all(abs(b$coef$est - c(ea, eb)) < mc))
  expect_equal(b$coef$sd, sqrt(c(sa, sb)), tolerance = 0.08)
  expect_true(all(b$coef$rhat < 1.01))
  expect_true(all(b$coef$lo < b$coef$med & b$coef$med < b$coef$hi))
  # the mode is the maximum-likelihood fit
  expect_equal(b$mode$est, acatlg(lan0, "y", "x")$coef$est,
               tolerance = 1e-10)
  expect_gt(b$fit[["acc"]], 0.6)
  expect_identical(b$fit[["div"]], 0)
  expect_identical(b$fam, "acat")
  expect_equal(unname(diag(b$vcov)), b$coef$sd^2, tolerance = 1e-12)
})

test_that("bayord() with a flat prior and many rows agrees with the fits", {
  d <- lansim(2000, 8)
  b <- bayord(d, "y", c("a", "b"), par = "b", psd = Inf, chains = 2,
              iter = 300, warm = 100, seed = 2)
  r <- acatlg(d, "y", c("a", "b"), par = "b")
  mc <- 4 * b$coef$sd / sqrt(b$coef$ess)
  expect_true(all(abs(b$coef$est - r$coef$est) < mc + 0.01))
  expect_equal(b$coef$sd, r$coef$se, tolerance = 0.15)
  expect_true(all(b$coef$rhat < 1.05))
  bc <- bayord(d, "y", c("a", "b"), fam = "cum", psd = Inf, chains = 2,
               iter = 300, warm = 100, seed = 2)
  g <- gologt(d, "y", c("a", "b"))
  mc <- 4 * bc$coef$sd / sqrt(bc$coef$ess)
  expect_true(all(abs(bc$coef$est - g$coef$est) < mc + 0.01))
  expect_identical(bc$fam, "cum")
})

test_that("bayord() gives the same draws for a seed", {
  a <- bayord(lan0, "y", "x", chains = 2, iter = 40, warm = 10, seed = 5,
              keep = TRUE)
  b <- bayord(lan0, "y", "x", chains = 2, iter = 40, warm = 10, seed = 5,
              keep = TRUE)
  expect_identical(a, b)
  expect_identical(dim(a$draws), c(80L, 4L))
  expect_identical(colnames(a$draws)[1], "(Intercept):1|2")
  c5 <- bayord(lan0, "y", "x", chains = 2, iter = 40, warm = 10, seed = 6)
  expect_false(identical(c5$coef, a$coef))
  # the prior pulls the slopes towards 0
  s <- bayord(lan0, "y", "x", psd = 0.1, chains = 1, iter = 41, warm = 10,
              seed = 5)
  expect_true(all(abs(s$coef$est) < 0.3))
  set.seed(2)
  expect_identical(nrow(bayord(lan0, "y", "x", chains = 1, iter = 5,
                               warm = 0)$coef), 4L)
  # too few draws for an effective size
  expect_true(all(is.na(bayord(lan0, "y", "x", chains = 1, iter = 5,
                               warm = 0, seed = 1)$coef$ess)))
})

test_that("goprob() summarises bayord() over its draws", {
  b <- bayord(lan0, "y", "x", psd = Inf, chains = 2, iter = 400, warm = 100,
              seed = 3, keep = TRUE)
  at <- data.frame(x = 0:1)
  g <- goprob(b, at)
  pr <- function(th, x) {
    e1 <- th[1] + x * th[3]
    e2 <- th[2] + x * th[4]
    c(1, exp(e1), exp(e1 + e2)) / (1 + exp(e1) + exp(e1 + e2))
  }
  ps <- apply(b$draws, 1, pr, x = 1)
  ps <- unname(ps)
  expect_equal(g$prob$p[4:6], rowMeans(ps), tolerance = 1e-12)
  expect_equal(g$prob$lo[4:6],
               unname(apply(ps, 1, stats::quantile, 0.025)),
               tolerance = 1e-12)
  expect_equal(g$prob$se[4:6], apply(ps, 1, stats::sd), tolerance = 1e-12)
  # without its draws: the normal of its means and covariance
  b$draws <- NULL
  n <- goprob(b, at)
  expect_equal(n$prob$p[4:6], pr(b$coef$est, 1), tolerance = 1e-12)
  expect_equal(n$prob$se, g$prob$se, tolerance = 0.1)
})

test_that("bayord() refuses what it cannot fit", {
  expect_error(bayord(lan0, "y", "x", fam = "probit"), "bayord: `fam`")
  expect_error(bayord(lan0, "y", "w", seed = 1), "names columns not in")
  for (p in list(0, -1, "a", c(1, 2), NA)) {
    expect_error(bayord(lan0, "y", "x", psd = p, seed = 1),
                 "`psd` must be one positive number, or Inf")
  }
  expect_error(bayord(lan0, "y", "x", chains = 0), "`chains` must be")
  expect_error(bayord(lan0, "y", "x", iter = 3), "`iter` must be")
  expect_error(bayord(lan0, "y", "x", warm = -1), "`warm` must be")
  expect_error(bayord(lan0, "y", "x", level = 2), "strictly between")
  expect_error(bayord(lan0, "y", "x", keep = "yes"), "`keep` must be TRUE")
  expect_error(bayord(lan0, "y", "x", seed = 0.5), "`seed` must be one")
  d <- lan0
  d$x2 <- d$x
  expect_error(bayord(d, "y", c("x", "x2"), psd = Inf, seed = 1),
               "not positive definite")
})

test_that("the diagnostics equal rhat() and ess_bulk() of posterior", {
  set.seed(3)
  x <- matrix(0, 200, 3)
  for (cc in 1:3) {
    v <- 0
    for (i in 1:200) {
      v <- 0.6 * v + rnorm(1)
      x[i, cc] <- v + cc / 4
    }
  }
  # R-hat, the bulk ESS, the median and a quantile of type 7 (src/lan.h)
  dg <- function(x, p = 0.5) {
    .Call(C_clab_r_svk, "landg", list(x = as.matrix(x), p = p))
  }
  expect_equal(dg(x)$rhat, 1.03013672121851, tolerance = 1e-12)
  expect_equal(dg(x)$ess, 119.761953494836, tolerance = 1e-10)
  # an odd number of draws: the middle one dropped from the split
  expect_equal(dg(x[1:199, ])$rhat, 1.03088118643415, tolerance = 1e-12)
  expect_equal(dg(x[1:199, ])$ess, 117.723660624837, tolerance = 1e-10)
  expect_true(is.na(dg(matrix(1, 10, 2))$rhat))
  expect_true(is.na(dg(matrix(1, 10, 2))$ess))
  expect_identical(dg(c(3, 1, 2))$med, 2)
  expect_identical(dg(c(4, 1, 2, 3))$med, 2.5)
  expect_identical(dg(c(1, 2, 3, 4), 0.25)$q,
                   unname(stats::quantile(1:4, 0.25)))
})

test_that("the sampler resets an impossible start and counts divergences", {
  d <- .lanord(lan0, "y", "x", NULL, NULL, "t")
  # a start far out in the tails, a step far too long: the Cholesky factor
  # of the covariance times 50, steps of 5
  r <- .lanml(d, "cum", 5, 100, "t", list(chains = 1, iter = 20, warm = 0,
                                          seed = 1, level = 0.95, eps = 5,
                                          nl = 3, sc = 50))
  expect_gt(r$div, 0)
  expect_true(all(is.finite(r$dr)))
  # a slope difference with no variance has no Wald test
  k <- .lanml(d, "cum", 5, 100, "t")
  w <- .lanml(d, "cum", 5, 100, "t", list(v0 = 0 * k$v))
  expect_true(is.na(w$stat[[1L]]))
  expect_identical(w$df[[1L]], 1)
})

test_that("the cumulative likelihood of bayord() is gologt()'s", {
  set.seed(12)
  n <- 600
  d <- data.frame(a = rbinom(n, 1, 0.5), b = rnorm(n))
  d$y <- cut(0.5 * d$a + 0.4 * d$b + stats::rlogis(n),
             c(-Inf, -1, 0, 1.2, Inf), labels = FALSE)
  g <- gologt(d, "y", c("a", "b"), par = "b")
  m <- .lanml(.lanord(d, "y", c("a", "b"), "b", NULL, "t"), "cum", Inf, 100,
              "t")
  expect_equal(m$th, g$coef$est, tolerance = 1e-5)
  expect_equal(m$ll, g$fit[["loglik"]], tolerance = 1e-9)
  expect_identical(m$conv, 1L)
})

test_that("acatlg and bayord results print as gologt results do", {
  set.seed(1)
  d <- data.frame(y = sample(1:3, 80, TRUE), x = rnorm(80))
  a <- acatlg(d, "y", "x")
  o <- capture.output(v <- withVisible(print(a)))
  expect_false(v$visible)
  expect_identical(v$value, a)
  expect_match(o[[1L]], "^acatlg: adjacent-category logit, 80 rows, 3 levels")
  # then the coefficients, and the test line of the same model by gologt()
  expect_identical(o[-c(1L, length(o))],
                   capture.output(print(a$coef, row.names = FALSE)))
  g <- capture.output(print(gologt(d, "y", "x", fam = "acat")))
  expect_identical(o[[length(o)]], g[[length(g)]])
  expect_identical(sub("^acatlg", "gologt", o[[1L]]), g[[1L]])
  expect_match(o[[length(o)]], "^against parallel slopes: LR ")
  b <- bayord(d, "y", "x", iter = 200, warm = 100, chains = 2, seed = 1)
  ob <- capture.output(print(b))
  expect_identical(ob[[1L]], paste("bayord: adjacent-category logit, 80",
                                   "rows, 3 levels; 2 chains of 200 draws",
                                   "after 100, acceptance",
                                   format(signif(b$fit[["acc"]], 3))))
  expect_identical(ob[-1L], capture.output(print(b$coef, row.names = FALSE)))
})
