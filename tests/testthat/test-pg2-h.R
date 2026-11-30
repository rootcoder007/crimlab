# The formulas of the help pages of R/hwk.R, R/hyq.R, R/ibench.R and
# R/ifx.R, computed from their definitions in plain R and compared with
# the functions.

test_that("hwkfit() and hwkres() follow the exponential Hawkes formulas", {
  set.seed(2)
  tt <- sort(runif(80, 0, 100))
  f <- hwkfit(tt, 100, kernel = "exp", base = "const")
  p <- f$par
  nu <- exp(p[["a0"]])
  eta <- p[["eta"]]
  b <- p[["beta"]]
  lam <- vapply(seq_along(tt), function(i) {
    nu + eta * sum(b * exp(-b * (tt[i] - tt[tt < tt[i]])))
  }, 0)
  ll <- sum(log(lam)) - nu * 100 - eta * sum(1 - exp(-b * (100 - tt)))
  expect_equal(f$loglik, ll, tolerance = 1e-8)
  expect_equal(f$aic, -2 * ll + 2 * 3, tolerance = 1e-8)
  r <- hwkres(f)
  big <- vapply(tt, function(s) {
    nu * s + eta * sum(1 - exp(-b * (s - tt[tt < s])))
  }, 0)
  expect_equal(r$tau, diff(c(0, big)), tolerance = 1e-8)
  expect_equal(r$u, 1 - exp(-r$tau), tolerance = 1e-12)
})

test_that("hwksim() count agrees with E N(T) of the page", {
  s <- hwksim(c(a0 = log(0.5), eta = 0.5, beta = 1), hor = 4000,
              seed = 3)
  en <- 0.5 * 4000 / 0.5 - 0.5 * 0.5 / (1 * 0.25) * (1 - exp(-0.5 * 4000))
  sdn <- sqrt(0.5 * 4000 / 0.5^3)
  expect_lt(abs(nrow(s) - en), 5 * sdn)
  expect_true(all(diff(s$t) >= 0))
  expect_true(all(s$t < 4000))
})

test_that("hypq() is the stationary law of the stated chain", {
  lam <- c(0.6, 0.4)
  pref <- rbind(c(1, 2), c(2, 1))
  h <- hypq(lam, pref, mu = 1)
  # states: {}, {1}, {2}, {1, 2}
  q <- matrix(0, 4, 4)
  q[1, 2] <- lam[1]
  q[1, 3] <- lam[2]
  q[2, 4] <- sum(lam)
  q[3, 4] <- sum(lam)
  q[2, 1] <- 1
  q[3, 1] <- 1
  q[4, 2] <- 1
  q[4, 3] <- 1
  diag(q) <- -rowSums(q)
  a <- rbind(t(q)[1:3, ], 1)
  p <- solve(a, c(0, 0, 0, 1))
  expect_equal(h$pfull, p[4], tolerance = 1e-12)
  expect_equal(unname(h$wl), c(p[2] + p[4], p[3] + p[4]), tolerance = 1e-12)
  a1 <- 1
  erl <- (a1^2 / 2) / (1 + a1 + a1^2 / 2)
  expect_equal(h$pfull, erl, tolerance = 1e-12)
  s <- sqrtlw(100, 10, busy = 0.2, metric = "grid", speed = 2)
  d <- sqrt(2 * pi) / 4 * sqrt(100 / (10 * 0.8))
  expect_equal(s$dist, d, tolerance = 1e-14)
  expect_equal(s$time, d / 2, tolerance = 1e-14)
})

test_that("ibench() benchmark, effective size and z of the page", {
  set.seed(6)
  n <- 600
  off <- sample(c("a", "b", "c"), n, TRUE)
  x <- cbind(night = rbinom(n, 1, ifelse(off == "a", 0.7, 0.4)))
  y <- rbinom(n, 1, 0.2 + 0.2 * x[, 1])
  r <- ibench(y, off, x, minn = 10)
  k <- off == "a"
  e <- fitted(stats::glm(k ~ x[, 1], family = binomial))
  w <- (e / (1 - e))[!k]
  b <- sum(w * y[!k]) / sum(w)
  ess <- sum(w)^2 / sum(w^2)
  rk <- mean(y[k])
  z <- (rk - b) / sqrt(rk * (1 - rk) / sum(k) + b * (1 - b) / ess)
  t <- r$tab[r$tab$off == "a", ]
  expect_equal(t$bench, b, tolerance = 1e-8)
  expect_equal(t$ess, ess, tolerance = 1e-8)
  expect_equal(t$z, z, tolerance = 1e-8)
  expect_equal(r$tab$q, stats::p.adjust(r$tab$p, "BH"), tolerance = 1e-12)
})

test_that("ifesc() with r = 0 is the two-way model carried by pre-means", {
  set.seed(1)
  d <- expand.grid(time = 1:8, unit = sprintf("u%d", 1:6))
  d$y <- rnorm(48) + as.integer(substr(d$unit, 2, 2))
  d$d <- as.integer(d$unit %in% c("u5", "u6") & d$time >= 6)
  d$y <- d$y + 2 * d$d
  f <- ifesc(d, "y", "d", "unit", "time", r = 0, se = "none")
  ym <- matrix(d$y, 8, 6)
  tm <- rowMeans(ym[, 1:4])
  eff <- NULL
  for (u in 5:6) {
    a <- mean(ym[1:5, u] - tm[1:5])
    eff <- c(eff, ym[6:8, u] - (tm[6:8] + a))
  }
  expect_equal(f$att$est, mean(eff), tolerance = 1e-8)
})
