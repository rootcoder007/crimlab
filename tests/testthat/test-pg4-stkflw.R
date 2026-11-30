# The stock and flow pages of R/stkflw.R recomputed in R from their help.

test_that("stkflw() follows D = A t = P L and its changes", {
  p <- c(1200, 1100, 1300)
  a <- c(400, 420, 380)
  r <- stkflw(people = p, adp = a, t = 365)
  d <- a * 365
  f <- r$flow
  expect_equal(f$days, d, tolerance = 1e-12)
  expect_equal(f$alos, d / p, tolerance = 1e-12)
  expect_equal(f$peochg, 100 * (p / p[1] - 1), tolerance = 1e-12)
  expect_equal(f$pshare[-1], log(p[-1] / p[1]) / log(d[-1] / d[1]),
               tolerance = 1e-12)
})

test_that("lostay() mean, interval and fits are those of its help", {
  x <- c(3, 10, 0, 45, 7, 120, 15, 15, 2)
  w <- c(1, 2, 1, 1, 3, 1, 2, 1, 1)
  r <- lostay(x, w = w, level = 0.9)
  v <- rep(x, w)
  n <- length(v)
  expect_equal(r$stay[["mean"]], mean(v), tolerance = 1e-12)
  expect_equal(r$stay[["sd"]], sd(v), tolerance = 1e-12)
  expect_equal(r$stay[["lo"]], mean(v) - qt(0.95, n - 1) * sd(v) / sqrt(n),
               tolerance = 1e-12)
  expect_equal(r$stay[["median"]], unname(quantile(v, 0.5)),
      tolerance = testthat_tolerance())
  u <- v[v > 0]
  m <- length(u)
  mu <- mean(log(u))
  s2 <- mean((log(u) - mu)^2)
  lam <- m / sum(u)
  al <- m / sum(log(u / min(u)))
  ll <- c(-sum(log(u)) - m / 2 * log(2 * pi * s2) - m / 2,
          m * log(lam) - lam * sum(u),
          m * log(al) + m * al * log(min(u)) - (al + 1) * sum(log(u)))
  expect_equal(r$fit$aic, 2 * c(2, 1, 2) - 2 * ll, tolerance = 1e-10)
  expect_equal(r$par[["alpha"]], al, tolerance = 1e-12)
})

test_that("bklog() rate, wait and backlog are those of its help", {
  a <- c(0, 1, 2.5, 4, 6)
  d <- c(3, 2, 7, NA, 9)
  r <- bklog(a, d, horizon = 8, target = 2)
  e <- pmin(ifelse(is.na(d), Inf, d), 8)
  dz <- !is.na(d) & d <= 8
  expect_equal(r$est[["rate"]], 5 / 8, tolerance = testthat_tolerance())
  expect_equal(r$est[["wait"]], mean((d - a)[dz]), tolerance = 1e-12)
  expect_equal(r$est[["occup"]], sum(e - a), tolerance = 1e-12)
  expect_equal(r$est[["backlog"]], sum(e - a) / 8, tolerance = 1e-12)
  expect_equal(r$need, 2 / (5 / 8), tolerance = 1e-12)
})

test_that("dktflw() clearance and its exact interval are those of its help", {
  rc <- c(100, 120, 90)
  dp <- c(95, 130, 70)
  r <- dktflw(recv = rc, disp = dp, win = 2, level = 0.9)
  f <- r$flow
  expect_equal(f$clear, dp / rc, tolerance = 1e-12)
  pl <- qbeta(0.05, dp, rc + 1)
  pu <- qbeta(0.95, dp + 1, rc)
  expect_equal(f$lo, pl / (1 - pl), tolerance = 1e-10)
  expect_equal(f$hi, pu / (1 - pu), tolerance = 1e-10)
  expect_equal(f$net, rc - dp, tolerance = testthat_tolerance())
})

test_that("lftab() is the actuarial table of its help", {
  br <- c(0, 30, 60, 90, 120)
  ev <- c(20, 15, 10, 5)
  ce <- c(4, 6, 2, 3)
  r <- lftab(br, events = ev, cens = ce, ci = "log")
  n <- sum(ev + ce)
  nj <- n - c(0, cumsum(ev + ce))[1:4]
  np <- nj - ce / 2
  q <- ev / np
  s <- cumprod(1 - q)
  v <- s^2 * cumsum(ev / (np * (np - ev)))
  tb <- r$tab
  expect_equal(tb$entering, nj, tolerance = testthat_tolerance())
  expect_equal(tb$surv, s, tolerance = 1e-12)
  expect_equal(tb$se, sqrt(v), tolerance = 1e-12)
  expect_equal(tb$hazard, ev / (30 * (np - ev / 2)), tolerance = 1e-12)
  expect_equal(tb$hi, pmin(1, s * exp(qnorm(0.975) * sqrt(v) / s)),
               tolerance = 1e-12)
  j <- which(s <= 0.5)[1]
  sp <- c(1, s)[j]
  expect_equal(r$median, br[j] + 30 * (sp - 0.5) / (sp - s[j]),
               tolerance = 1e-12)
})

test_that("trnmat() probabilities, stationary law and Theil index", {
  st <- c("a", "b", "b", "c", "a", "a", "c", "b", "a", "c", "b")
  id <- c(1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3)
  r <- trnmat(st, id)
  cn <- matrix(0, 3, 3, dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
  for (k in 2:11) if (id[k] == id[k - 1]) {
    cn[st[k - 1], st[k]] <- cn[st[k - 1], st[k]] + 1
  }
  expect_equal(unname(r$count), unname(cn), tolerance = testthat_tolerance())
  p <- cn / rowSums(cn)
  expect_equal(unname(r$prob), unname(p), tolerance = 1e-14)
  e <- eigen(t(p))
  pv <- Re(e$vectors[, which.min(abs(e$values - 1))])
  expect_equal(unname(r$pi), pv / sum(pv), tolerance = 1e-10)
  off <- cn
  diag(off) <- 0
  s <- off[row(off) != col(off)] / sum(off)
  th <- sum(ifelse(s > 0, s * log(6 * s), 0))
  expect_equal(r$summ[["theil"]], th, tolerance = 1e-12)
  expect_equal(r$summ[["stay"]], sum(diag(cn)) / sum(cn), tolerance = 1e-14)
})
