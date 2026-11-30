# hdbang(), crwalk() and rnnhcl() recomputed in R from the formulas of
# their help pages.

test_that("hdbang() one pass is the median rule of its help", {
  set.seed(11)
  p <- cbind(x = runif(30), y = runif(30))
  v <- rnorm(30)
  nn <- 6
  cm <- cos(135 * pi / 180) + 1e-12
  d <- as.matrix(dist(p))
  out <- v
  for (i in 1:30) {
    o <- order(d[i, ], seq_len(30))
    nb <- setdiff(o, i)[1:nn]
    lo <- hi <- numeric(0)
    for (a in 1:(nn - 1)) for (b in (a + 1):nn) {
      u <- p[nb[a], ] - p[i, ]
      w <- p[nb[b], ] - p[i, ]
      if (sum(u * w) / sqrt(sum(u^2) * sum(w^2)) <= cm) {
        lo <- c(lo, min(v[nb[a]], v[nb[b]]))
        hi <- c(hi, max(v[nb[a]], v[nb[b]]))
      }
    }
    if (length(lo)) out[i] <- median(c(median(lo), v[i], median(hi)))
  }
  expect_equal(hdbang(p, v = v, nn = nn), out, tolerance = 1e-12)
  expect_identical(hdbang(p, v = v, nn = nn, iter = 0), v)
})

test_that("crwalk() fit and displacement are those of its help", {
  set.seed(2)
  a <- cumsum(rnorm(15, 0, 0.6))
  p <- cbind(x = cumsum(cos(a) * runif(15, 0.5, 2)),
             y = cumsum(sin(a) * runif(15, 0.5, 2)))
  n <- 15
  dx <- diff(p[, 1])
  dy <- diff(p[, 2])
  l <- sqrt(dx^2 + dy^2)
  ph <- atan2(dy, dx)
  tu <- diff(ph)
  t0 <- ifelse(tu <= -pi, tu + 2 * pi, tu)
  tu <- ifelse(tu > pi, tu - 2 * pi, t0)
  r <- crwalk(p, h = 16, nsim = 50, seed = 3)
  expect_equal(unname(r$fit), c(n - 1, mean(l), mean(l^2), mean(cos(tu)),
                                mean(sin(tu)), ph[n - 1]),
               tolerance = 1e-12)
  ob <- vapply(1:16, function(k) {
    if (k >= n) return(NA_real_)
    mean((p[(k + 1):n, 1] - p[1:(n - k), 1])^2 +
           (p[(k + 1):n, 2] - p[1:(n - k), 2])^2)
  }, FUN.VALUE = 0)
  expect_equal(r$msd$obs, ob, tolerance = 1e-12)
  cc <- mean(cos(tu))
  k <- 1:16
  ex <- k * mean(l^2) + 2 * mean(l)^2 * cc / (1 - cc) *
    (k - (1 - cc^k) / (1 - cc))
  expect_equal(r$msd$exp, ex, tolerance = 1e-12)
  # every simulated move is an observed step length
  st <- sqrt(diff(t(cbind(p[n, 1], r$sim$x)))^2 +
               diff(t(cbind(p[n, 2], r$sim$y)))^2)
  expect_true(all(vapply(st, function(s) min(abs(s - l)), 0) < 1e-9))
  expect_equal(r$msd$x, colMeans(r$sim$x), tolerance = 1e-12)
  expect_equal(r$msd$sdy, apply(r$sim$y, 2, sd), tolerance = 1e-12)
})

test_that("rnnhcl() thresholds and links are those of its help", {
  set.seed(5)
  b <- cbind(x = rnorm(50), y = rnorm(50))
  s <- runif(50, 1, 3)
  x <- rbind(b[1:20, ], cbind(x = rnorm(8, 2, 0.05), y = rnorm(8, 2, 0.05)))
  n <- nrow(x)
  h <- 0.7
  pp <- 0.3
  z <- qnorm(pp)
  f <- 0.5 + z * sqrt((4 - pi) / (4 * pi * n))
  lam <- apply(x, 1, function(q) {
    n * sum(s * exp(-((q[1] - b[, 1])^2 + (q[2] - b[, 2])^2) / (2 * h^2))) /
      (2 * pi * h^2 * sum(s))
  })
  r <- rnnhcl(x, base = b, bw = s, h = h, p = pp, minpts = 3)
  expect_equal(r$thr, f / sqrt(lam), tolerance = 1e-12)
  d <- as.matrix(dist(x))
  lk <- d < f / sqrt(outer(lam, lam, "+") / 2)
  diag(lk) <- FALSE
  deg <- rowSums(lk)
  asg <- rep(NA_integer_, n)
  g <- 0L
  for (i in order(-deg, seq_len(n))) {
    if (deg[i] == 0 || !is.na(asg[i])) next
    g <- g + 1L
    asg[i] <- g
    asg[is.na(asg) & lk[i, ]] <- g
  }
  sz <- tabulate(asg, g)
  keep <- order(-sz, seq_len(g))
  keep <- keep[sz[keep] >= 3]
  cl <- match(asg, keep)
  expect_identical(r$cl, cl)
  expect_equal(r$clusters$points, sz[keep], tolerance = testthat_tolerance())
})
