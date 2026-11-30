# Second, independent routes to results the real-data checks could only
# check in part: each expected value is computed here from the definition
# (a closed form, a direct implementation, or another package under
# skip_if_not_installed()), never from the function's own output.

test_that("apcie() is the minimum-norm solution of the fitted predictor", {
  # the intrinsic estimator is the solution of X b = eta with no
  # component along the null vector: b = X^+ eta, X^+ the Moore-Penrose
  # inverse, eta the log rates fitted by any Poisson fit of the design
  set.seed(3)
  A <- 4
  P <- 3
  C <- A + P - 1
  ck <- outer(1:A, 1:P, function(i, j) j - i + A)
  pop <- matrix(round(runif(A * P, 2e4, 6e4)), A)
  eta <- outer(c(-0.8, 0.3, 0.2, -0.1), c(-0.1, 0, 0.2), "+") +
    matrix(seq(-0.3, 0.3, length.out = C)[ck], A)
  y <- matrix(rpois(A * P, pop * exp(-5 + eta)), A)
  r <- apcie(y, pop)
  d <- data.frame(y = c(y), e = c(pop), a = factor(row(y)),
                  p = factor(col(y)), k = factor(c(ck)))
  ef <- function(f, nl) {
    m <- matrix(0, length(f), nl - 1)
    for (i in seq_along(f)) {
      v <- as.integer(f[i])
      if (v < nl) m[i, v] <- 1 else m[i, ] <- -1
    }
    m
  }
  X <- cbind(1, ef(d$a, A), ef(d$p, P), ef(d$k, C))
  # the design without its last column spans the same space at full rank
  g <- glm(d$y ~ X[, -ncol(X)] - 1, poisson, offset = log(d$e),
           control = glm.control(epsilon = 1e-13, maxit = 100))
  h <- log(fitted(g)) - log(d$e)
  s <- svd(X)
  keep <- s$d > 1e-9 * s$d[1]
  b <- drop(s$v[, keep] %*% (crossprod(s$u[, keep], h) / s$d[keep]))
  full <- function(v) c(v, -sum(v))
  est <- c(b[1], full(b[1 + 1:(A - 1)]), full(b[A + 1:(P - 1)]),
           full(b[A + P - 1 + 1:(C - 1)]))
  expect_equal(r$coef$est, est, tolerance = 1e-6)
  # each effect sums to 0, and the estimate has no part along B0
  b0 <- c(0, 1:(A - 1) - (A + 1) / 2, -(1:(P - 1) - (P + 1) / 2),
          1:(C - 1) - (C + 1) / 2)
  expect_lt(abs(sum(b0 * b)), 1e-8)
})

test_that("mcartst() equals the closed form of a monotone pattern", {
  # x always seen, y missing on some rows: the ML estimates have the closed
  # form of Anderson (1957), and Little's d^2 is computed from them
  set.seed(8)
  n <- 60
  x <- rnorm(n)
  y <- 0.6 * x + rnorm(n)
  y[sample(n, 18)] <- NA
  o <- !is.na(y)
  m <- sum(o)
  mx <- mean(x)
  sxx <- mean((x - mx)^2)
  xc <- x[o]
  yc <- y[o]
  bt <- sum((xc - mean(xc)) * (yc - mean(yc))) / sum((xc - mean(xc))^2)
  a0 <- mean(yc) - bt * mean(xc)
  s2 <- mean((yc - a0 - bt * xc)^2)
  mu <- c(mx, a0 + bt * mx)
  sg <- matrix(c(sxx, bt * sxx, bt * sxx, s2 + bt^2 * sxx), 2)
  dv <- c(mean(xc), mean(yc)) - mu
  d2 <- m * drop(dv %*% solve(sg) %*% dv) +
    (n - m) * (mean(x[!o]) - mu[1])^2 / sg[1, 1]
  r <- mcartst(data.frame(x = x, y = y), maxit = 10000, tol = 1e-12)
  expect_equal(unname(r$mu), mu, tolerance = 1e-9)
  expect_equal(unname(r$sigma), sg, tolerance = 1e-9)
  expect_equal(r$statistic, d2, tolerance = 1e-8)
  expect_identical(r$df, 1)
  expect_equal(r$p_value, pchisq(d2, 1, lower.tail = FALSE),
               tolerance = 1e-8)
})

test_that("cxvol()'s count model is the Laplace fit of the matched frame", {
  # as many complex person-years as others: one-to-one matching without
  # replacement keeps every row, so the matched frame is the sample, and
  # the Poisson random-intercept model is fitted here by its own Laplace
  # likelihood
  set.seed(21)
  n <- 240
  p <- data.frame(
    year = rep(2025:2026, n / 2),
    gender = sample(c("Male", "Female"), n, TRUE),
    age = sample(c("18 to 24", "25 to 49", "50+"), n, TRUE),
    rc = sample(c("A", "B", "C", "D", "E"), n, TRUE),
    cx = rep(0:1, each = n / 2)
  )
  u <- c(A = -0.3, B = 0, C = 0.2, D = 0.4, E = -0.1)
  p$vm <- rpois(n, exp(-0.5 + 0.35 * p$cx + u[p$rc]))
  r <- cxvol(p, fam = "poisson")$res
  expect_identical(r$nm, as.integer(n))
  X <- model.matrix(~ cx + age + gender + factor(year), p)
  cl <- split(seq_len(n), p$rc)
  ll <- function(th) {
    b <- th[-length(th)]
    s2 <- exp(2 * th[length(th)])
    f <- drop(X %*% b)
    sum(vapply(cl, function(i) {
      v <- 0
      for (it in 1:50) {
        mu <- exp(f[i] + v)
        g <- sum(p$vm[i] - mu) - v / s2
        v <- v + g / (sum(mu) + 1 / s2)
      }
      mu <- exp(f[i] + v)
      sum(p$vm[i] * (f[i] + v) - mu - lgamma(p$vm[i] + 1)) - v^2 / (2 * s2) -
        0.5 * log(s2) - 0.5 * log(sum(mu) + 1 / s2)
    }, 0))
  }
  g0 <- glm(vm ~ cx + age + gender + factor(year), poisson, p)
  o <- optim(c(coef(g0), log(0.3)), ll, method = "BFGS",
             control = list(fnscale = -1, reltol = 1e-14, maxit = 1000))
  expect_identical(o$convergence, 0L)
  expect_equal(r$irr, exp(o$par[["cx"]]), tolerance = 1e-5)
  skip_if_not_installed("lme4")
  m <- lme4::glmer(vm ~ cx + age + gender + factor(year) + (1 | rc), p,
                   poisson, nAGQ = 1)
  expect_equal(r$irr, exp(lme4::fixef(m)[["cx"]]), tolerance = 1e-4)
})

test_that("stacel() equals a direct search-circle implementation", {
  set.seed(5)
  x <- c(rnorm(15, 2, 0.2), rnorm(12, 7, 0.25), runif(30, 0, 10))
  y <- c(rnorm(15, 2, 0.2), rnorm(12, 6, 0.25), runif(30, 0, 10))
  win <- c(0, 10, 0, 10)
  nx <- ny <- 21
  rr <- 0.6
  ref <- function(top, minpts) {
    gx <- win[1] + (win[2] - win[1]) * (0:(nx * ny - 1) %% nx) / (nx - 1)
    gy <- win[3] + (win[4] - win[3]) * (0:(nx * ny - 1) %/% nx) / (ny - 1)
    inc <- outer(seq_along(gx), seq_along(x), function(q, i) {
      (x[i] - gx[q])^2 + (y[i] - gy[q])^2 <= rr^2
    })
    cnt <- rowSums(inc)
    o <- order(-cnt, seq_along(cnt))
    o <- o[cnt[o] >= 2][seq_len(min(top, sum(cnt >= 2)))]
    # components of the kept circles, joined through shared points
    lab <- seq_along(o)
    repeat {
      ch <- FALSE
      for (i in seq_along(x)) {
        h <- which(inc[o, i])
        if (length(h) > 1 && length(unique(lab[h])) > 1) {
          lab[lab %in% lab[h]] <- min(lab[h])
          ch <- TRUE
        }
      }
      if (!ch) break
    }
    pt <- rep(NA_integer_, length(x))
    for (i in seq_along(x)) {
      h <- which(inc[o, i])
      if (length(h)) pt[i] <- lab[h[1]]
    }
    tb <- table(pt)
    big <- as.integer(names(tb)[tb >= minpts])
    pt[!pt %in% big] <- NA
    pt
  }
  part <- function(v) {
    s <- split(seq_along(v), v)
    s[order(vapply(s, min, 0))]
  }
  for (tp in c(1, 5, 1000)) {
    r <- stacel(x, y, win = win, nx = nx, ny = ny, r = rr, top = tp,
                minpts = 4)
    e <- ref(tp, 4)
    expect_identical(unname(part(r$cl)), unname(part(e)))
    if (any(!is.na(e))) {
      k <- r$cl[!is.na(r$cl)]
      expect_equal(r$clusters$mx[sort(unique(k))],
                   as.vector(tapply(x, r$cl, mean)), tolerance = 1e-12)
    }
  }
})

test_that("nnhclu() at the first order follows its stated rule", {
  set.seed(9)
  x <- c(rnorm(8, 0, 0.1), rnorm(6, 3, 0.1), 1.5, 6, 9, rnorm(5, 6, 0.4))
  y <- c(rnorm(8, 0, 0.1), rnorm(6, 1, 0.1), 4, 0, 9, rnorm(5, 5, 0.4))
  fd <- 0.5
  ref <- function(minpts) {
    lk <- as.matrix(dist(cbind(x, y))) < fd
    diag(lk) <- FALSE
    nl <- rowSums(lk)
    cl <- rep(NA_integer_, length(x))
    k <- 0L
    for (i in order(-nl, seq_along(nl))) {
      if (nl[i] == 0 || !is.na(cl[i])) next
      m <- c(i, which(lk[i, ] & is.na(cl)))
      if (length(m) >= minpts) {
        k <- k + 1L
        cl[m] <- k
      } else {
        cl[m] <- 0L
      }
    }
    cl[cl == 0L] <- NA
    cl
  }
  part <- function(v) {
    s <- split(seq_along(v), v)
    unname(s[order(vapply(s, min, 0))])
  }
  r <- nnhclu(x, y, fixd = fd, minpts = 3, maxord = 1)
  expect_identical(part(r$cl[, 1]), part(ref(3)))
  # the random-expectation threshold of the help, m units in area A
  a <- 150
  q <- nnhclu(x, y, area = a, p = 0.1, minpts = 3, maxord = 1)
  m <- length(x)
  th <- 0.5 * sqrt(a / m) + qnorm(0.1) * sqrt((4 - pi) * a / (4 * pi)) / m
  expect_equal(unique(q$clusters$thresh), th, tolerance = 1e-12)
})

test_that("cmdsf() is cmdscale() with its fit and the normalised stress", {
  set.seed(2)
  D <- as.matrix(dist(matrix(rnorm(24), 8))) + 0.3 * (1 - diag(8))
  r <- cmdsf(D, ndim = 2)
  s <- cmdscale(D, k = 2, eig = TRUE)
  expect_equal(abs(r$coords), abs(unname(s$points)), tolerance = 1e-8)
  expect_equal(r$eigen, s$eig[1:2], tolerance = 1e-8)
  # Mardia's criterion as cmdscale() gives it (first GOF, eigenvalues
  # kept positive here)
  expect_equal(r$fit, s$GOF[1], tolerance = 1e-10)
  # the square root of normalised raw stress (Borg and Groenen 2005,
  # section 11.1): sum (dhat - delta)^2 over sum delta^2
  dh <- as.matrix(dist(s$points))
  k <- D > 0
  expect_equal(r$stress, sqrt(sum((dh[k] - D[k])^2) / sum(D[k]^2)),
               tolerance = 1e-10)
})

test_that("scboot() aligns each Basic Space replicate's sign", {
  # one dimension: the replicates must agree in sign with the full-data
  # weights, so no replicate's weights point against them
  set.seed(4)
  z <- outer(rnorm(40), c(-2, -1, 1, 2)) + matrix(rnorm(160, 0, 0.3), 40)
  w <- bbscal(z, ndim = 2, minscale = 8)$weights[, 1]
  r <- scboot(z, method = "blackbox", nboot = 30, seed = 3)
  # an aligned replicate differs from the full fit by sampling error only:
  # every percentile interval lies on the side of 0 of its full-data
  # weight; replicates of either sign would straddle 0
  expect_identical(sign(r$lo), sign(w))
  expect_identical(sign(r$hi), sign(w))
  expect_identical(sign(r$mean), sign(w))
  # the Procrustean similarity transformation (Jacoby and Armstrong 2014,
  # p. 271) makes each replicate the least-squares fit of the full-data
  # positions by s T y + t: its centroid is theirs and the residual is
  # orthogonal to it
  expect_equal(r$est, w, tolerance = 1e-12)
  expect_identical(dim(r$reps), c(30L, length(w)))
  for (b in 1:30) {
    v <- r$reps[b, ]
    expect_equal(mean(v), mean(w), tolerance = 1e-12)
    expect_lt(abs(sum((w - v) * (v - mean(v)))), 1e-10)
  }
  # the summaries are those of the aligned replicates, and the region is
  # the ellipse (z - est)^2 / S = qchisq(0.95, 1) in one dimension
  expect_equal(r$se, apply(r$reps, 2, sd), tolerance = 1e-12)
  expect_equal(r$mean, colMeans(r$reps), tolerance = 1e-12)
  expect_equal(r$lo, apply(r$reps, 2, quantile, 0.025, names = FALSE),
               tolerance = 1e-12)
  q <- sqrt(qchisq(0.95, 1))
  expect_equal(r$elo, w - q * r$se, tolerance = 1e-12)
  expect_equal(r$ehi, w + q * r$se, tolerance = 1e-12)
})

test_that("cmdsf() reproduces Borg and Groenen's classical scaling example", {
  # Borg and Groenen (2005), section 12.2, pp. 263-264: the first four
  # faces of their Table 4.4; the book prints two decimals
  D <- matrix(c(0, 4.05, 8.25, 5.57,
                4.05, 0, 2.54, 2.69,
                8.25, 2.54, 0, 2.11,
                5.57, 2.69, 2.11, 0), 4)
  r <- cmdsf(D, ndim = 2)
  bk <- matrix(c(20.52, 1.64, -18.08, -4.09,
                 1.64, -0.83, 2.05, -2.87,
                 -18.08, 2.05, 11.39, 4.63,
                 -4.09, -2.87, 4.63, 2.33), 4)
  expect_lt(max(abs(r$B - bk)), 0.006)
  expect_lt(max(abs(r$eigen - c(35.71, 3.27))), 0.006)
  xb <- matrix(c(4.62, 0.09, -3.63, -1.08, 0.07, -1.11, -0.34, 1.38), 4)
  expect_lt(max(abs(abs(r$coords) - abs(xb))), 0.006)
  # Lambda = 35.71, 3.27, 0, -5.57: fit = (35.71 + 3.27) / 44.55
  expect_lt(abs(r$fit - (35.71 + 3.27) / (35.71 + 3.27 + 5.57)), 1e-3)
  # stress is the root of eq. 11.1 with w_ij = 1, here over i < j
  dh <- as.matrix(dist(r$coords))
  u <- upper.tri(D)
  expect_equal(r$stress, sqrt(sum((D[u] - dh[u])^2) / sum(D[u]^2)),
               tolerance = 1e-12)
  # a pair of dissimilarity 0 has weight 0 in both sums
  D0 <- D
  D0[1, 2] <- D0[2, 1] <- 0
  r0 <- cmdsf(D0, ndim = 2)
  d0 <- as.matrix(dist(r0$coords))
  k <- u & D0 > 0
  expect_equal(r0$stress, sqrt(sum((D0[k] - d0[k])^2) / sum(D0[k]^2)),
               tolerance = 1e-12)
})

test_that("stmavg() is CrimeStat's spatial-temporal moving average", {
  # Levine (2013), chapter 12, p. 12.13: the mean centre of the span
  # centred on each event in time order; span 5 has 3, 4, 5, ..., 4, 3
  # events, worked out here by hand on 7 events given out of time order
  x <- c(0, 10, 2, 6, 4, 12, 8)
  y <- c(1, 0, 3, 2, 5, 4, 6)
  t <- c(1, 6, 2, 4, 3, 7, 5)
  r <- stmavg(x, y, t = t, span = 5)
  # in time order the x are 0, 2, 4, 6, 8, 10, 12 and the y 1, 3, 5, 2,
  # 6, 0, 4
  xs <- c(2, 3, 4, 6, 8, 9, 10)
  ys <- c(3, 11 / 4, 17 / 5, 16 / 5, 17 / 5, 3, 10 / 3)
  o <- order(t)
  expect_equal(r$mx[o], xs, tolerance = 1e-14)
  expect_equal(r$my[o], ys, tolerance = 1e-14)
  expect_identical(as.numeric(r$n[o]), c(3, 4, 5, 5, 5, 4, 3))
})

test_that("kmpart(init = \"cells\") follows CrimeStat's seeding", {
  # Levine (2013), chapter 8, endnote i: a 100 x 100 grid over the
  # bounding box, cells by decreasing count, a cell centre a seed when at
  # least t * 0.5 * sqrt(A / N) from every earlier seed, then points to
  # the nearest seed and seeds to the centre of minimum distance until no
  # point moves; written out here on a square box with distinct counts
  set.seed(12)
  x <- c(rnorm(40, 20, 3), rnorm(25, 70, 4), rnorm(12, 45, 2), 0, 100)
  y <- c(rnorm(40, 30, 3), rnorm(25, 60, 4), rnorm(12, 85, 2), 0, 100)
  b <- c(0, 100, 0, 100)
  side <- 1
  sep <- 4 * 0.5 * sqrt(100 * 100 / length(x))
  ix <- floor((x - b[1]) / side)
  iy <- floor((y - b[3]) / side)
  code <- ix + 101 * iy
  tb <- table(code)
  cc <- as.numeric(names(tb))
  ord <- order(-as.vector(tb), cc)
  sx <- sy <- numeric(0)
  for (q in ord) {
    cx <- b[1] + (cc[q] %% 101 + 0.5) * side
    cy <- b[3] + (cc[q] %/% 101 + 0.5) * side
    if (all(sqrt((cx - sx)^2 + (cy - sy)^2) >= sep)) {
      sx <- c(sx, cx)
      sy <- c(sy, cy)
    }
    if (length(sx) == 3) break
  }
  r <- kmpart(x, y, k = 3, init = "cells", cell = c(side, sep),
              upd = "weber")
  near <- function(px, py) {
    apply(cbind(x, y), 1, function(p) which.min((p[1] - px)^2 +
                                                  (p[2] - py)^2))
  }
  # the clusters from those seeds: nearest seed, then Weber points by
  # Weiszfeld's iteration, until no point moves
  cl <- near(sx, sy)
  repeat {
    for (g in 1:3) {
      m <- cbind(x, y)[cl == g, , drop = FALSE]
      w <- colMeans(m)
      for (it in 1:2000) {
        d <- pmax(sqrt(rowSums((m - rep(w, each = nrow(m)))^2)), 1e-12)
        w <- colSums(m / d) / sum(1 / d)
      }
      sx[g] <- w[1]
      sy[g] <- w[2]
    }
    c2 <- near(sx, sy)
    if (all(c2 == cl)) break
    cl <- c2
  }
  part <- function(v) {
    s <- split(seq_along(v), v)
    unname(s[order(vapply(s, min, 0))])
  }
  expect_identical(part(r$cl), part(cl))
  expect_equal(sort(r$cen$x), sort(sx), tolerance = 1e-6)
})

test_that("ousim() takes sigma as lm()'s residual standard error", {
  set.seed(9)
  y <- 20 + as.numeric(arima.sim(list(ar = 0.7), 80, sd = 2))
  r <- ousim(y, npath = 2, days = 1)
  f <- lm(diff(y) ~ head(y, -1))
  expect_equal(r$sigma, summary(f)$sigma, tolerance = 1e-12)
  expect_equal(r$theta, -unname(coef(f)[2]), tolerance = 1e-12)
  expect_equal(r$mu, -unname(coef(f)[1] / coef(f)[2]), tolerance = 1e-12)
  # by hand: n = 80 values, 79 pairs, RSS / (79 - 2)
  expect_equal(r$sigma, sqrt(sum(resid(f)^2) / 77), tolerance = 1e-12)
})
