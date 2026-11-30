# itsreg(): segmented regression. References: values of the
# specification (lm, sandwich's NeweyWest, glm(poisson) computed once), lm()
# and glm() of stats, sandwich's values stored in ref/itsreg.txt, and the
# formulas of the help page typed out.

its <- c(52, 55, 49, 58, 54, 60, 57, 61, 59, 63, 62, 66,
         48, 45, 50, 47, 44, 46, 43, 45, 41, 44, 40, 42)

test_that("itsreg: least squares with the Newey-West variance", {
  r <- itsreg(its, at = 12, lag = 2)
  expect_output(print(r))
  expect_identical(r$coef$term, c("(const)", "trend", "level", "slope"))
  expect_equal(r$coef$est, c(50.318182, 1.181818, -15.757576, -1.821678),
               tolerance = 1e-6)
  expect_equal(r$coef$se, c(0.932416, 0.105847, 1.030054, 0.121078),
               tolerance = 1e-5)
  expect_equal(r$chk[["dw"]], 3.473289, tolerance = 1e-6)
  expect_equal(r$fit$cf[24], 78.68182, tolerance = 1e-6)
  expect_equal(r$fit$fit[24], 41.0641, tolerance = 1e-5)
  # the automatic lag is 2 here (bandwidth 2.376)
  a <- itsreg(its, at = 12)
  expect_identical(a$lag, 2)
  expect_equal(a$coef$se, r$coef$se, tolerance = testthat_tolerance())
  # lag 0 is White's HC1
  t <- 1:24
  p <- as.numeric(t > 12)
  f <- lm(its ~ t + p + I((t - 12) * p))
  x <- model.matrix(f)
  e <- resid(f)
  b <- solve(crossprod(x))
  hc <- b %*% crossprod(x * e) %*% b * 24 / 20
  w <- itsreg(its, at = 12, lag = 0)
  expect_equal(w$coef$se, sqrt(unname(diag(hc))), tolerance = 1e-10)
  # the Bartlett sum typed out at lag 3
  g <- x * e
  m <- crossprod(g)
  for (l in 1:3) {
    gl <- crossprod(g[(l + 1):24, ], g[1:(24 - l), ])
    m <- m + (1 - l / 4) * (gl + t(gl))
  }
  v <- b %*% m %*% b * 24 / 20
  expect_equal(itsreg(its, at = 12, lag = 3)$vcov, v, ignore_attr = TRUE,
               tolerance = 1e-10)
  # t intervals on n - k degrees of freedom
  q <- qt(0.95, 20)
  expect_equal(itsreg(its, at = 12, lag = 2, level = 0.9)$coef$lo,
               r$coef$est - q * r$coef$se, tolerance = testthat_tolerance())
  expect_equal(r$coef$p, 2 * pt(-abs(r$coef$est / r$coef$se), 20),
      tolerance = testthat_tolerance())
  # the covariances of sandwich's NeweyWest() (prewhite = FALSE, adjust =
  # TRUE) and its bandwidth, stored in ref/itsreg.txt by dev/ref/itsreg.R
  nw <- refget("itsreg")
  for (l in 0:4) {
    expect_equal(itsreg(its, at = 12, lag = l)$vcov, nw$lag[[l + 1]],
                 ignore_attr = TRUE, tolerance = 1e-10)
  }
  expect_equal(a$vcov, nw$auto, ignore_attr = TRUE, tolerance = 1e-10)
  set.seed(3)
  z <- cumsum(rnorm(150)) + 0.1 * (1:150) - 3 * (1:150 > 90)
  tt <- 1:150
  pp <- as.numeric(tt > 90)
  expect_equal(sum(z), nw$z$inp, tolerance = 1e-12, info = "inputs changed")
  expect_equal(itsreg(z, at = 90)$vcov, nw$z$nw, ignore_attr = TRUE,
               tolerance = 1e-10)
  expect_identical(itsreg(z, at = 90)$lag, nw$z$bw)
})

test_that("itsreg: effects, fitted values and the counterfactual", {
  r <- itsreg(its, at = 12, lag = 2, k = c(0, 1, 6))
  v <- r$vcov
  b <- r$coef$est
  for (k in c(0, 1, 6)) {
    i <- match(k, r$eff$k)
    expect_equal(r$eff$est[i], b[3] + k * b[4],
        tolerance = testthat_tolerance())
    expect_equal(r$eff$se[i], sqrt(v[3, 3] + 2 * k * v[3, 4] + k^2 * v[4, 4]),
        tolerance = testthat_tolerance())
  }
  x <- cbind(1, 1:24, 1:24 > 12, (1:24 - 12) * (1:24 > 12))
  expect_equal(r$fit$fit, as.vector(x %*% b), tolerance = testthat_tolerance())
  x0 <- x
  x0[, 3:4] <- 0
  expect_equal(r$fit$cf, as.vector(x0 %*% b), tolerance = testthat_tolerance())
  se <- sqrt(rowSums((x0 %*% v) * x0))
  expect_equal(r$fit$cfhi, r$fit$cf + qt(0.975, 20) * se,
      tolerance = testthat_tolerance())
  # default horizons: 1 and the periods to the end
  expect_equal(itsreg(its, at = 12)$eff$k, c(1, 12),
      tolerance = testthat_tolerance())
  # Durbin-Watson and Ljung-Box from their definitions
  e <- its - r$fit$fit
  expect_equal(r$chk[["dw"]], sum(diff(e)^2) / sum(e^2),
      tolerance = testthat_tolerance())
  ac <- acf(e, lag.max = 4, plot = FALSE)$acf[-1]
  expect_equal(r$acf, ac, tolerance = testthat_tolerance())
  expect_equal(r$chk[["lb"]],
               Box.test(e, 4, type = "Ljung-Box")$statistic[[1]],
                   tolerance = testthat_tolerance())
  expect_output(print(r), "itsreg: 24 periods")
})

test_that("itsreg: Poisson and quasi-Poisson", {
  r <- itsreg(its, at = 12, mthd = "poisson", lag = 2)
  expect_equal(r$coef$est, c(3.925387, 0.020397, -0.280681, -0.034756),
               tolerance = 1e-5)
  t <- 1:24
  p <- as.numeric(t > 12)
  ex <- c(rep(1000, 12), rep(1100, 12))
  f <- glm(its ~ t + p + I((t - 12) * p), poisson, offset = log(ex),
           control = glm.control(epsilon = 1e-14))
  q <- itsreg(its, at = 12, mthd = "quasi", expo = ex)
  fq <- glm(its ~ t + p + I((t - 12) * p), quasipoisson, offset = log(ex),
            control = glm.control(epsilon = 1e-14))
  expect_equal(q$coef$est, unname(coef(fq)), tolerance = 1e-9)
  expect_equal(q$coef$se, unname(sqrt(diag(vcov(fq)))), tolerance = 1e-8)
  expect_equal(q$disp, summary(fq)$dispersion, tolerance = 1e-8)
  # rate ratios and the fitted counts with the exposure
  r <- itsreg(its, at = 12, mthd = "poisson", expo = ex, lag = 1)
  b <- r$coef$est
  expect_equal(r$eff$est, exp(b[3] + c(1, 12) * b[4]),
      tolerance = testthat_tolerance())
  expect_equal(r$fit$fit, unname(fitted(f)), tolerance = 1e-9)
  expect_equal(r$fit$cf, ex * exp(b[1] + b[2] * t),
      tolerance = testthat_tolerance())
  expect_equal(r$coef$p, 2 * pnorm(-abs(b / r$coef$se)),
      tolerance = testthat_tolerance())
  # the sandwich from its definition
  x <- model.matrix(f)
  g <- x * (its - fitted(f))
  bi <- solve(crossprod(x * fitted(f), x))
  gl <- crossprod(g[2:24, ], g[1:23, ])
  v <- bi %*% (crossprod(g) + 0.5 * (gl + t(gl))) %*% bi * 24 / 20
  expect_equal(r$vcov, v, ignore_attr = TRUE, tolerance = 1e-8)
  expect_equal(r$vcov, refget("itsreg")$pois, ignore_attr = TRUE,
               tolerance = 1e-8)
})

test_that("itsreg: Prais-Winsten iterated to convergence", {
  r <- itsreg(its, at = 12, mthd = "pw")
  expect_true(r$conv)
  t <- 1:24
  x <- cbind(1, t, t > 12, (t - 12) * (t > 12))
  b <- qr.coef(qr(x), its)
  rho <- 0
  for (i in 1:500) {
    u <- its - x %*% b
    new <- sum(u[-1] * u[-24]) / sum(u[-24]^2)
    c1 <- sqrt(1 - new^2)
    xs <- rbind(c1 * x[1, ], x[-1, ] - new * x[-24, ])
    ys <- c(c1 * its[1], its[-1] - new * its[-24])
    b <- qr.coef(qr(xs), ys)
    if (abs(new - rho) < 1e-13) break
    rho <- new
  }
  expect_equal(r$rho, rho, tolerance = 1e-8)
  expect_equal(r$coef$est, unname(b), tolerance = 1e-8)
  e <- ys - xs %*% b
  s2 <- sum(e^2) / 20
  expect_equal(r$coef$se, unname(sqrt(diag(s2 * solve(crossprod(xs))))),
               tolerance = 1e-7)
  expect_equal(r$disp, s2, tolerance = 1e-8)
  expect_true(is.na(r$lag))
})

test_that("itsreg: seasons, harmonics and two interruptions", {
  set.seed(5)
  n <- 60
  t <- 1:n
  mo <- month.abb[(t - 1) %% 12 + 1]
  y <- 20 + 0.2 * t - 4 * (t > 24) + 0.3 * (t - 24) * (t > 24) -
    2 * (t > 40) + 3 * sin(2 * pi * t / 12) + rnorm(n)
  r <- itsreg(y, at = c(24, 40), seas = mo, lag = 1)
  f <- lm(y ~ t + I(t > 24) + I((t - 24) * (t > 24)) + I(t > 40) +
            I((t - 40) * (t > 40)) + factor(mo, sort(unique(mo))))
  expect_equal(r$coef$est, unname(coef(f)), tolerance = 1e-10)
  expect_identical(r$coef$term[3:6], c("level1", "slope1", "level2",
                                       "slope2"))
  expect_identical(r$coef$term[7], "seas:Aug")
  expect_identical(nrow(r$eff), 4L)
  h <- itsreg(y, at = c(24, 40), harm = 2, per = 12, lag = 1)
  fh <- lm(y ~ t + I(t > 24) + I((t - 24) * (t > 24)) + I(t > 40) +
             I((t - 40) * (t > 40)) + sin(2 * pi * t / 12) +
             cos(2 * pi * t / 12) + sin(4 * pi * t / 12) +
             cos(4 * pi * t / 12))
  expect_equal(h$coef$est, unname(coef(fh)), tolerance = 1e-10)
  # the counterfactual keeps the seasons
  b <- h$coef$est
  expect_equal(h$fit$cf, unname(b[1] + b[2] * t + model.matrix(fh)[, 7:10] %*%
                                  b[7:10])[, 1],
                                      tolerance = testthat_tolerance())
  nw <- refget("itsreg")$harm
  expect_equal(sum(y), nw$inp, tolerance = 1e-12, info = "inputs changed")
  expect_equal(h$vcov, nw$nw, ignore_attr = TRUE, tolerance = 1e-9)
})

test_that("itsreg: a control series", {
  set.seed(7)
  t <- 1:30
  cy <- 40 + 0.5 * t + rnorm(30)
  y <- 42 + 0.5 * t - 5 * (t > 15) + rnorm(30)
  r <- itsreg(y, at = 15, ctl = cy, lag = 2)
  g <- rep(1:0, each = 30)
  tt <- c(t, t)
  p <- as.numeric(tt > 15)
  x <- cbind(1, tt, p, (tt - 15) * p)
  x <- cbind(x, x * g)
  yy <- c(y, cy)
  b <- solve(crossprod(x), crossprod(x, yy))
  expect_equal(r$coef$est, as.vector(b), tolerance = 1e-10)
  expect_identical(r$coef$term[5:8], c("grp", "grp:trend", "grp:level",
                                       "grp:slope"))
  # scores of the two series summed per period (Driscoll and Kraay)
  sc <- x * as.vector(yy - x %*% b)
  sc <- sc[1:30, ] + sc[31:60, ]
  m <- crossprod(sc)
  for (l in 1:2) {
    gl <- crossprod(sc[(l + 1):30, ], sc[1:(30 - l), ])
    m <- m + (1 - l / 3) * (gl + t(gl))
  }
  bi <- solve(crossprod(x))
  expect_equal(r$vcov, bi %*% m %*% bi * 60 / 52, ignore_attr = TRUE,
               tolerance = 1e-10)
  expect_equal(r$eff$est[1], b[7] + b[8], tolerance = testthat_tolerance())
  # the counterfactual drops the series' own changes only
  x0 <- x[1:30, ]
  x0[, 7:8] <- 0
  expect_equal(r$fit$cf, as.vector(x0 %*% b), tolerance = testthat_tolerance())
  rp <- itsreg(y, at = 15, ctl = cy, mthd = "poisson", lag = 0)
  fp <- suppressWarnings(glm(yy ~ x - 1, poisson,
                            control = glm.control(epsilon = 1e-14)))
  expect_equal(rp$coef$est, unname(coef(fp)), tolerance = 1e-8)
})

test_that("itsreg: edge cases and errors", {
  # an exact line: standard errors 0, no tests
  y <- c(1:6, 10:15)
  r <- itsreg(y, at = 6, lag = 1)
  expect_equal(r$coef$se, rep(0, 4), tolerance = testthat_tolerance())
  expect_true(all(is.na(r$coef$p)))
  # periods need not start at 1
  r1 <- itsreg(its, t = 2001:2024, at = 2012, lag = 2)
  r2 <- itsreg(its, at = 12, lag = 2)
  expect_equal(r1$coef$est[3:4], r2$coef$est[3:4],
      tolerance = testthat_tolerance())
  expect_equal(r1$coef$se[3:4], r2$coef$se[3:4],
      tolerance = testthat_tolerance())
  # `at` between two periods: the level change is measured at `at`
  r3 <- itsreg(its, at = 12.5, lag = 2)
  expect_equal(r3$coef$est[3], r2$coef$est[3] + 0.5 * r2$coef$est[4],
      tolerance = testthat_tolerance())
  expect_warning(itsreg(its, at = 12, seas = c(rep(c("a", "b"), 6),
                                               rep(c("a", "b", "c"), 4)),
                        lag = 1),
                 "seasons before and after")
  r <- itsreg(its, at = 12, lag = 2)
  op <- par(no.readonly = TRUE)
  pdf(NULL)
  d <- plot(r)
  dev.off()
  par(op)
  expect_true(is.list(d) || is.data.frame(d))
  errs("itsreg", list(
    list("`at` is missing", its),
    list("`at` must lie", its, at = 30),
    list("three or more", its, at = 2),
    list("three or more", its, at = c(10, 12)),
    list("`t`", its, t = 24:1, at = 12),
    list("`y`", c(its[-1], NA), at = 12),
    list("`y`", -its, at = 12, mthd = "poisson"),
    list("`expo`", its, at = 12, expo = rep(1, 24)),
    list("`expo`", its, at = 12, mthd = "poisson", expo = rep(0, 24)),
    list("`cexpo`", its, at = 12, mthd = "poisson", cexpo = rep(1, 24)),
    list("not available with `ctl`", its, at = 12, mthd = "pw", ctl = its),
    list("equally spaced", its, t = c(1:23, 30), at = 12, mthd = "pw"),
    list("`lag`", its, at = 12, lag = 24),
    list("`harm` needs", its, at = 12, harm = 1),
    list("linear combination", its, at = 12, harm = 1, per = 1),
    list("`level`", its, at = 12, level = 0)
  ))
})

test_that("Prais-Winsten takes a series the segments fit exactly", {
  # rounding residuals of an exact fit have no autocorrelation to estimate
  for (y in list(rep(5, 24), c(1:12, 18:29))) {
    r <- itsreg(y, at = 12, mthd = "pw")
    expect_identical(r$rho, 0)
  }
})
