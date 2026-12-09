# A covariate with a large origin and its interaction with a dummy,
# X = [a + 1e6, d, (a + 1e6) d], is the model of [a, d, a d]: per-column
# centring leaves it ill-conditioned (about 1e12), so the standardised
# columns are orthogonalised in order (src/dstd.h ortho()) and the fits are
# mapped back exactly. Reference: glm() on the same data, logLik
# -132.136603705036, interaction -0.728407905061421 (se 0.400473751647854).

dorth <- function() {
  set.seed(1234)
  n <- 240
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + x1 - 0.5 * x2 + rnorm(n)
  yb <- rbinom(n, 1, plogis(0.3 + x1 - 0.5 * x2))
  yc <- rnbinom(n, mu = exp(0.3 + 0.4 * x1 - 0.2 * x2), size = 3)
  yp <- rpois(n, exp(0.3 + 0.4 * x1 - 0.2 * x2))
  d <- rbinom(n, 1, 0.5)
  list(y = y, yb = yb, yc = yc, yp = yp,
       D0 = cbind(a = x1, b = d, c = x1 * d),
       D6 = cbind(a = x1 + 1e6, b = d, c = (x1 + 1e6) * d),
       g = rep(1:24, 10), t = rep(1:10, each = 24))
}

test_that("a shifted interaction fits as the unshifted one", {
  s <- dorth()
  r <- lgtreg(s$D6, s$yb)
  expect_equal(-r$dev / 2, -132.136603705036, tolerance = 1e-10)
  expect_equal(r$coef[[4]], -0.728407905061421, tolerance = 1e-8)
  expect_equal(r$se[[4]], 0.400473751647854, tolerance = 1e-6)
  fits <- list(
    nbreg = function(D) {
      f <- nbreg(s$yc, D)
      c(f$loglik, f$coef$est[4], f$coef$se[4])
    },
    svyglr = function(D) {
      f <- svyglr(s$y, D)
      c(f$coef$est[4], f$coef$se[4])
    },
    fepnl = function(D) {
      f <- fepnl(s$y, D, s$g, s$t)
      c(f$coef$est[3], f$coef$se[3])
    },
    cmpreg = function(D) cmpreg(s$yp, D)$loglik,
    zicnt = function(D) zicnt(s$yp, D)$loglik,
    hurdle = function(D) zicnt(s$yp, D, type = "hurdle")$loglik
  )
  ref <- list(nbreg = c(-383.812351844504, -0.017012759205307,
                        0.138825182291197),
              svyglr = c(-0.112272221114292, 0.151255398771205),
              fepnl = c(-0.177093990526228, 0.167305168107867),
              cmpreg = -357.904954346062, zicnt = -357.841381745405,
              hurdle = -359.684177183796)
  for (k in names(fits)) {
    expect_equal(fits[[k]](s$D6), ref[[k]], tolerance = 1e-8, info = k)
    expect_equal(fits[[k]](s$D0), ref[[k]], tolerance = 1e-8, info = k)
  }
})

test_that("qntreg with weights fits a covariate + 1e9 as the unshifted one", {
  s <- dorth()
  set.seed(9)
  w <- runif(240, 0.5, 2)
  x2 <- rnorm(240)
  a <- s$D0[, "a"]
  r0 <- qntreg(s$y, cbind(a = a, b = x2), 0.2, se = "iid", w = w)$coef
  r9 <- qntreg(s$y, cbind(a = a + 1e9, b = x2), 0.2, se = "iid", w = w)$coef
  expect_equal(r9$est[2:3], r0$est[2:3], tolerance = 1e-7)
  expect_equal(r9$se[2:3], r0$se[2:3], tolerance = 1e-6)
})
