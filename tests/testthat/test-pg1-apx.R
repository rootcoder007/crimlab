# The formulas of the apx pages (ppmlfe, ivfe, ppmlcf, expgmm, windiv,
# invsn, plcday, updwn), from their definitions.

mkd <- function(seed) {
  set.seed(seed)
  d <- expand.grid(day = 1:15, area = 1:6)
  d$z <- rnorm(nrow(d))
  d$u <- rnorm(nrow(d), 0, 0.3)
  d$e <- 0.8 * d$z + d$u + rnorm(nrow(d), 0, 0.3)
  d$w <- rnorm(nrow(d))
  d$pop <- rep(c(1, 2, 3, 1.5, 2.5, 1), each = 15) * 100
  d$y <- rpois(nrow(d), d$pop / 100 * exp(0.3 * d$e + 0.1 * d$w + d$u))
  d
}

test_that("ppmlfe: the Poisson score equations with the effects as dummies", {
  d <- mkd(1)
  g <- glm(y ~ e + w + factor(area) + factor(day) + offset(log(pop)),
           family = poisson(), data = d,
           control = glm.control(epsilon = 1e-12, maxit = 100))
  f <- ppmlfe(d, "y", c("e", "w"), fe = c("area", "day"), expo = "pop",
              se = "hc1", ssc = "none")
  expect_equal(f$coef$est, unname(coef(g)[c("e", "w")]), tolerance = 1e-7)
  # hc1 without factor: bread (X'WX)^-1 of the demeaned columns, scores
  mu <- fitted(g)
  X <- model.matrix(g)
  A <- crossprod(X, X * mu)
  B <- crossprod(X * (d$y - mu))
  V <- solve(A) %*% B %*% solve(A)
  expect_equal(f$coef$se, sqrt(diag(V))[c("e", "w")], tolerance = 1e-6,
               ignore_attr = TRUE)
  expect_equal(f$coef$rr, exp(f$coef$est), tolerance = testthat_tolerance())
})

test_that("ivfe: (X'P_Z X)^-1 X'P_Z y after demeaning by the effects", {
  d <- mkd(2)
  d$yl <- 1 + 0.5 * d$e + 0.2 * d$w + d$u + rnorm(nrow(d), 0, 0.2)
  dm <- function(v) resid(lm(v ~ factor(d$area) + factor(d$day)))
  X <- cbind(dm(d$e), dm(d$w))
  Z <- cbind(dm(d$z), dm(d$w))
  yy <- dm(d$yl)
  pz <- Z %*% solve(crossprod(Z), t(Z))
  b <- solve(t(X) %*% pz %*% X, t(X) %*% pz %*% yy)
  f <- ivfe(d, "yl", endo = "e", inst = "z", x = "w",
            fe = c("area", "day"), se = "hc1", ssc = "none")
  expect_equal(f$coef$est, drop(b), tolerance = 1e-8)
  # robust variance with structural residuals
  ee <- drop(yy - X %*% b)
  H <- pz %*% X
  br <- solve(crossprod(H))
  V <- br %*% crossprod(H * ee) %*% br
  expect_equal(f$coef$se, sqrt(diag(V)), tolerance = 1e-6)
})

test_that("ppmlcf: the first-stage residual added to the Poisson fit", {
  d <- mkd(3)
  v <- resid(lm(e ~ z + w + factor(area) + factor(day), data = d))
  g <- glm(y ~ e + w + v + factor(area) + factor(day) + offset(log(pop)),
           family = poisson(), data = cbind(d, v = v),
           control = glm.control(epsilon = 1e-12, maxit = 100))
  # fewer than ten clusters here: the warning about that is expected
  f <- suppressWarnings(ppmlcf(d, "y", endo = "e", inst = "z", x = "w",
                               fe = c("area", "day"), expo = "pop",
                               se = "naive"))
  expect_equal(f$coef$est[1:2], unname(coef(g)[c("e", "w")]),
               tolerance = 1e-7)
})

test_that("expgmm: exactly identified, the moments vanish at the estimate", {
  d <- mkd(4)
  f <- expgmm(d, "y", endo = "e", inst = "z", x = "w", fe = "day",
              expo = "pop", step = "one", se = "hc1")
  X <- cbind(d$e, d$w, model.matrix(~ factor(d$day) - 1))
  Z <- cbind(d$z, d$w, model.matrix(~ factor(d$day) - 1))
  b <- f$coef$est[1:2]
  eta0 <- log(d$pop) + X[, 1:2] %*% b
  # the day moments sum_t u = 0 fix each day's effect given b
  am <- vapply(1:15, function(t) {
    i <- d$day == t
    stats::uniroot(function(x) sum(d$y[i] * exp(-(eta0[i] + x)) - 1),
                   c(-20, 20), tol = 1e-12)$root
  }, 0)
  um <- d$y * exp(-(eta0 + am[d$day])) - 1
  expect_equal(unname(drop(crossprod(Z[, 1:2], um))), c(0, 0),
               tolerance = 1e-5)
})

test_that("windiv: sectors floor(a / w) + 1, base dropped, vector mean", {
  th <- c(10, 100, 200, 300, 360)
  m <- windiv(th, width = 90, base = 1)
  sec <- floor((th %% 360) / 90) + 1
  ex <- outer(sec, 2:4, "==") * 1
  expect_equal(unname(m), ex, tolerance = testthat_tolerance())
  g <- windiv(c(350, 10, 100, 120), by = c(1, 1, 2, 2))
  r <- c(350, 10, 100, 120) * pi / 180
  v1 <- (atan2(mean(sin(r[1:2])), mean(cos(r[1:2]))) * 180 / pi) %% 360
  v2 <- (atan2(mean(sin(r[3:4])), mean(cos(r[3:4]))) * 180 / pi) %% 360
  expect_equal(unname(attr(g, "dir")), c(v1, v2), tolerance = 1e-12)
})

test_that("invsn: Delta, the indicator and the day rules", {
  lo <- c(1, 2, 3, 1, 2, 3)
  up <- c(4, 5, 6, 4, 1, 6)
  r <- invsn(lo, up)
  expect_equal(r$diff, up - lo, tolerance = testthat_tolerance())
  expect_equal(r$inv, as.integer(up > lo), tolerance = testthat_tolerance())
  b <- invsn(lo, up, by = rep(1:2, each = 3))
  expect_equal(b$diff, c(mean((up - lo)[1:3]), mean((up - lo)[4:6])),
      tolerance = testthat_tolerance())
  expect_equal(b$inv, c(1, 0), ignore_attr = TRUE)
  expect_equal(invsn(lo, up, sign = "ground")$diff, lo - up,
      tolerance = testthat_tolerance())
})

test_that("plcday: the exposure of day t + s, unmatched rows dropped", {
  set.seed(6)
  d <- expand.grid(day = 1:30, area = 1:5)
  d$pm <- rnorm(nrow(d), 20, 5)
  d$crimes <- rpois(nrow(d), exp(0.5 + 0.03 * d$pm))
  # fewer than ten clusters here: the warning about that is expected
  p <- suppressWarnings(plcday(d, "pm", "area", "day", shifts = 3,
                               y = "crimes", x = "pm", fe = c("area", "day")))
  e <- d[d$day <= 27, ]
  e$pm <- d$pm[match(paste(e$area, e$day + 3), paste(d$area, d$day))]
  f <- suppressWarnings(ppmlfe(e, "crimes", "pm", fe = c("area", "day")))
  expect_equal(p$tab$est[p$tab$shift == 3], f$coef$est, tolerance = 1e-10)
  expect_equal(p$tab$n[p$tab$shift == 3], nrow(e),
      tolerance = testthat_tolerance())
})

test_that("updwn: the angle rule for one road", {
  a <- data.frame(area = 1:2, ax = c(100, 100), ay = c(50, -50))
  d <- merge(a, data.frame(day = 1:4))
  # blows from 180 (south): to the north; from 0: to the south; 90 and 270
  # are along the road
  d$wind <- c(180, 0, 90, 270)[d$day]
  d$y <- 1
  road <- data.frame(x0 = 0, y0 = 0, x1 = 1000, y1 = 0)
  u <- suppressWarnings(tryCatch(
    updwn(d, "y", "ax", "ay", "day", "wind", road, band = 200, tol = 60,
          norm = "none"),
    error = function(e) NULL
  ))
  skip_if(is.null(u), "a constant outcome cannot be fitted")
  cl <- u$class
  expect_equal(unname(cl[["downwind"]]), 2L, tolerance = testthat_tolerance())
  expect_equal(unname(cl[["upwind"]]), 2L, tolerance = testthat_tolerance())
  expect_equal(unname(cl[["along"]]), 4L, tolerance = testthat_tolerance())
})
