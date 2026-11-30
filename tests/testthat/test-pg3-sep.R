# The formulas of the spatial epidemiology pages (R/sep.R).

w3 <- rbind(c(0, 1, 0), c(1, 0, 1), c(0, 1, 0))

test_that("bayout(), bufexp(), kerexp() follow their help", {
  x <- c(3, 5, 2, 4, 6, 3, 4, 12)
  r <- bayout(x, w = 6, at = 8)
  s <- sum(x[2:7])
  expect_equal(r$ub, qnbinom(0.95, size = s + 0.5, prob = 6 / 7),
      tolerance = testthat_tolerance())
  expect_equal(r$alarm, x[8] > r$ub, tolerance = testthat_tolerance())
  rec <- cbind(x = c(0, 1, 5), y = c(0, 1, 5))
  src <- cbind(x = c(0.5, 4), y = c(0.5, 4))
  b <- bufexp(rec, src = src, r = 1.5)
  d <- sqrt(outer(rec[, 1], src[, 1], "-")^2 +
              outer(rec[, 2], src[, 2], "-")^2)
  expect_equal(b$count, rowSums(d <= 1.5), tolerance = testthat_tolerance())
  expect_equal(b$near, apply(d, 1, min), tolerance = testthat_tolerance())
  k <- kerexp(rec, src = src, h = 2)
  expect_equal(k, rowSums(exp(-(d / 2)^2 / 2) / (2 * pi)) / 4,
               tolerance = 1e-14)
})

test_that("lerprc(), bym2sc(), spbias() follow their help", {
  L <- diag(rowSums(w3)) - w3
  expect_equal(lerprc(w3, 0.5, 2), 2 * (0.5 * L + 0.5 * diag(3)),
               ignore_attr = TRUE)
  w4 <- rbind(c(0, 1, 1, 0), c(1, 0, 1, 0), c(1, 1, 0, 1), c(0, 0, 1, 0))
  Q <- diag(rowSums(w4)) - w4
  e <- eigen(Q, symmetric = TRUE)
  k <- e$values > 1e-10 * max(e$values)
  G <- e$vectors[, k] %*% diag(1 / e$values[k]) %*% t(e$vectors[, k])
  r <- bym2sc(w4, 2, 0.4)
  sc <- exp(mean(log(diag(G))))
  expect_equal(r$scale, sc, tolerance = 1e-10)
  expect_equal(r$cov, (0.6 * diag(4) + 0.4 * G / sc) / 2, tolerance = 1e-10,
               ignore_attr = TRUE)
  d <- rbind(c(0, 1, 5), c(1, 0, -1), c(5, -1, 0))
  bb <- c(1, 0.5, 0.25)
  s <- spbias(d, bb)
  ex <- ifelse(d == -1, -10, bb[pmax(pmin(d, 2), 0) + 1])
  expect_equal(s$bias, ex, ignore_attr = TRUE)
})

test_that("ecolrg() Poisson is glm() with the offset; evfilt() Moran I", {
  set.seed(1)
  x <- rnorm(30)
  e <- runif(30, 3, 8)
  y <- rpois(30, e * exp(0.2 + 0.4 * x))
  f <- ecolrg(y, e, x)
  g <- glm(y ~ x, family = poisson(), offset = log(e))
  expect_equal(unname(f$coef), unname(coef(g)), tolerance = 1e-8)
  w <- 1 * (abs(outer(1:8, 1:8, "-")) == 1)
  v <- c(1, 2, 2.5, 4, 3.5, 3, 1.5, 1)
  r <- evfilt(v, w, method = "aic")
  M <- diag(8) - matrix(1 / 8, 8, 8)
  e <- eigen(M %*% w %*% M, symmetric = TRUE)
  k <- abs(colSums(e$vectors)) < 1e-8
  lam <- e$values[k]
  expect_equal(sort(r$mi, decreasing = TRUE),
               8 / sum(w) * sort(lam, decreasing = TRUE),
               tolerance = 1e-8)
})

test_that("spsir() conserves each patch; sfrail() pll is its objective", {
  s <- spsir(c(10, 0, 0), w3, rep(1000, 3), beta = 0.6, gamma = 0.2,
             tmax = 60, dt = 0.5)
  tot <- s$S + s$I + s$R
  expect_equal(tot[nrow(tot), ], rep(1000, 3), tolerance = 1e-8)
  expect_equal(s$attack, sum(s$R[nrow(s$R), ]) / 3000, tolerance = 1e-12)
  expect_equal(s$r0, 3, tolerance = testthat_tolerance())
  i <- 0:29
  x <- sin(i)
  t <- 0.5 + ((i * 7) %% 11) / 5 * exp(-0.5 * x - 0.3 * (i %% 3))
  d <- as.numeric(i %% 5 != 0)
  a <- i %% 3 + 1
  f <- sfrail(t, d, x, a, w3)
  rho <- f$shape
  eta <- x * f$coef + f$frail[a]
  ll <- sum(d * (log(rho) + (rho - 1) * log(t) + eta) - t^rho * exp(eta))
  Q <- diag(rowSums(w3)) - w3
  pen <- f$tau * sum(f$frail * (Q %*% f$frail)) / 2
  expect_equal(f$pll, ll - pen, tolerance = 1e-8)
})
