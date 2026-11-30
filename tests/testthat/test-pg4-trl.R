# tpsurf() and the trial pages of R/trl.R recomputed from their help.

test_that("tpsurf() solves the thin-plate system of its help", {
  set.seed(1)
  x <- runif(12)
  y <- runif(12)
  z <- sin(3 * x) + y^2
  lam <- 0.01
  r <- tpsurf(x, y, z, lam = lam, nx = 5)
  ph <- function(d) ifelse(d > 0, d^2 * log(d), 0)
  k <- ph(as.matrix(dist(cbind(x, y))))
  tt <- cbind(1, x, y)
  a <- rbind(cbind(k + lam * diag(12), tt), cbind(t(tt), matrix(0, 3, 3)))
  cf <- solve(a, c(z, 0, 0, 0))
  fs <- function(u, v) {
    sum(cf[1:12] * ph(sqrt((u - x)^2 + (v - y)^2))) + cf[13] + cf[14] * u +
      cf[15] * v
  }
  expect_equal(r$fitted, unname(mapply(fs, x, y)), tolerance = 1e-8)
  expect_equal(r$z[2, 3], unname(fs(r$x[2], r$y[3])), tolerance = 1e-8)
})

test_that("rndtst() exact p-value enumerates every assignment", {
  y <- c(5.1, 6.3, 4.8, 7.2, 6.9, 5.5, 8.0, 4.9)
  tr <- c(0, 1, 0, 1, 1, 0, 1, 0)
  r <- rndtst(y, tr)
  cb <- utils::combn(8, 4)
  st <- apply(cb, 2, function(i) mean(y[i]) - mean(y[-i]))
  t0 <- mean(y[tr == 1]) - mean(y[tr == 0])
  e <- 1e-9 * (abs(t0) + max(abs(y)))
  pg <- mean(st >= t0 - e)
  pl <- mean(st <= t0 + e)
  expect_equal(r$tab$est, t0, tolerance = 1e-12)
  expect_equal(r$tab$p, min(1, 2 * min(pg, pl)), tolerance = 1e-12)
  expect_true(r$exact)
})

test_that("ltnsq() analysis of variance is that of its help", {
  set.seed(2)
  k <- 4
  b <- ltnsq(k = k, seed = 1)
  d <- b$design
  y <- rnorm(16) + as.numeric(factor(d$trt))
  a <- ltnsq(y = y, row = d$row, col = d$col, trt = d$trt)
  f <- anova(lm(y ~ factor(d$row) + factor(d$col) + factor(d$trt)))
  expect_equal(a$tab$ss[1:3], f$`Sum Sq`[1:3], tolerance = 1e-10)
  expect_equal(a$tab$f[3], f$`F value`[3], tolerance = 1e-10)
})

test_that("fct2k() effects are 2 / N sum x y", {
  set.seed(3)
  d <- fct2k(3)$design
  y <- rnorm(16)
  r <- fct2k(3, y = y)
  x <- as.matrix(rbind(d, d))
  expect_equal(r$eff$est[r$eff$effect == "A"], 2 / 16 * sum(x[, "A"] * y),
               tolerance = 1e-12)
  ab <- x[, "A"] * x[, "B"]
  expect_equal(r$eff$est[r$eff$effect == "AB"], 2 / 16 * sum(ab * y),
               tolerance = 1e-12)
})

test_that("blndix() Bang index and rctanc() rows are those of their help", {
  x <- matrix(c(30, 10, 10, 25, 10, 15), 2)
  b <- blndix(x)
  n1 <- sum(x[1, ])
  pc <- x[1, 1] / n1
  pw <- x[1, 2] / n1
  expect_equal(b$est[2], pc - pw, tolerance = 1e-12)
  expect_equal(b$se[2], sqrt((pc * (1 - pc) + pw * (1 - pw) + 2 * pc * pw) /
                               n1), tolerance = 1e-12)
  set.seed(4)
  n <- 40
  z <- rep(0:1, 20)
  xc <- rnorm(n)
  y <- 1 + 0.5 * z + xc + rnorm(n)
  r <- rctanc(y, z, x = xc)
  u <- r$tab[r$tab$method == "unadj", ]
  expect_equal(u$est, mean(y[z == 1]) - mean(y[z == 0]), tolerance = 1e-12)
  expect_equal(u$se, sqrt(var(y[z == 1]) / 20 + var(y[z == 0]) / 20),
               tolerance = 1e-12)
  xm <- xc - mean(xc)
  zz <- cbind(1, z, xm, z * xm)
  f <- lm.fit(zz, y)
  h <- rowSums((zz %*% solve(crossprod(zz))) * zz)
  ai <- (solve(crossprod(zz)) %*% t(zz))[2, ]
  l <- r$tab[r$tab$method == "lin", ]
  expect_equal(l$est, unname(f$coefficients[2]), tolerance = 1e-10)
  expect_equal(l$se, sqrt(sum(ai^2 * f$residuals^2 / (1 - h))),
               tolerance = 1e-10)
})
