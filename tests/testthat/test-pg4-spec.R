# The pages of R/spec.R: each documented formula recomputed in plain R on
# a small case and compared with the function.

test_that("fair() counts, rates, Wilson ends and mcc are those of its help", {
  set.seed(1)
  g <- rep(c("a", "b"), each = 40)
  y <- rbinom(80, 1, 0.4)
  s <- plogis(rnorm(80, ifelse(y == 1, 0.7, -0.7)))
  s[3] <- 0.5
  r <- fair(s, y, g, cut = 0.5, conf = 0.9)
  z <- qnorm(0.95)
  wl <- function(x, m) {
    c0 <- (x + z^2 / 2) / (m + z^2)
    h <- z / (m + z^2) * sqrt(x * (m - x) / m + z^2 / 4)
    c(c0 - h, c0 + h)
  }
  for (k in 1:2) {
    i <- g == c("a", "b")[k]
    p <- s[i] > 0.5
    tp <- sum(p & y[i] == 1)
    fp <- sum(p & y[i] == 0)
    tn <- sum(!p & y[i] == 0)
    fn <- sum(!p & y[i] == 1)
    n <- sum(i)
    expect_equal(unlist(r$cnt[k, c("tp", "fp", "tn", "fn", "n")]),
                 c(tp = tp, fp = fp, tn = tn, fn = fn, n = n),
                     tolerance = testthat_tolerance())
    xm <- rbind(c(tp + tn, n), c(tp, tp + fn), c(tn, tn + fp),
                c(fp, fp + tn), c(fn, fn + tp), c(tp, tp + fp),
                c(tn, tn + fn), c(tp + fp, n))
    nm <- c("acc", "tpr", "tnr", "fpr", "fnr", "ppv", "npv", "ppos")
    expect_equal(unlist(r$met[k, nm]), setNames(xm[, 1] / xm[, 2], nm),
                 tolerance = 1e-14)
    w <- t(apply(xm, 1, function(v) wl(v[1], v[2])))
    expect_equal(unname(unlist(r$lo[k, nm])), w[, 1], tolerance = 1e-12)
    expect_equal(unname(unlist(r$hi[k, nm])), w[, 2], tolerance = 1e-12)
    mcc <- (tp * tn - fp * fn) /
      sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    expect_equal(r$met$mcc[k], mcc, tolerance = 1e-12)
    expect_equal(r$met$fnfp[k], fn / fp, tolerance = testthat_tolerance())
  }
  expect_equal(r$rat$tpr, r$met$tpr / r$met$tpr[1], tolerance = 1e-14)
})

test_that("tlvc() and tlvlr() follow the formulas of their help", {
  set.seed(2)
  it <- rep(1:6, times = c(2, 3, 3, 2, 4, 3))
  th <- matrix(rnorm(12, 5, 2), 6)
  x <- th[it, ] + matrix(rnorm(34, 0, 0.3), 17)
  b <- tlvc(x, it)
  n <- 17
  m <- 6
  ni <- tabulate(it)
  mi <- rowsum(x, it) / ni
  mu <- colMeans(x)
  e <- x - mi[it, ]
  u <- crossprod(e) / (n - m)
  dm <- sweep(mi, 2, mu)
  sb <- crossprod(dm * sqrt(ni))
  cc <- (sb - (m - 1) * u) / (n - sum(ni^2) / n)
  expect_equal(unname(b$mu), unname(mu), tolerance = 1e-12)
  expect_equal(unname(b$u), unname(u), tolerance = 1e-12)
  expect_equal(unname(b$c), unname(cc), tolerance = 1e-12)
  q <- function(r, mm) {
    drop(t(r) %*% solve(mm, r)) + as.numeric(determinant(mm)$modulus)
  }
  a <- th[1, ] + 0.1
  bb <- th[2, ]
  na <- 3
  nb <- 2
  w <- (na * a + nb * bb) / (na + nb)
  ll <- 0.5 * (q(a - mu, u / na + cc) + q(bb - mu, u / nb + cc) -
                 q(a - bb, u / na + u / nb) - q(w - mu, u / (na + nb) + cc))
  r <- tlvlr(a, bb, na, nb, b)
  expect_equal(r[["ln"]], ll, tolerance = 1e-10)
  expect_equal(r[["log10"]], ll / log(10), tolerance = 1e-10)
})

test_that("aorwt() weights are the overlaps of its help", {
  f <- c(3600 * 22, 3600 * 33.5, 100, 5000)
  e <- c(3600 * 26, 3600 * 34.5, NA, 5000 + 60)
  a <- aorwt(f, e, bw = 3600, nb = 24, origin = 0, each = TRUE)
  ov <- function(s, t) {
    vapply(0:23, function(b) {
      tot <- 0
      for (d in floor(s / 86400):floor(t / 86400)) {
        lo <- d * 86400 + b * 3600
        tot <- tot + max(0, min(t, lo + 3600) - max(s, lo))
      }
      tot / (t - s)
    }, FUN.VALUE = 0)
  }
  expect_equal(a$w[1, ], ov(f[1], e[1]), tolerance = 1e-12)
  expect_equal(a$w[2, ], ov(f[2], e[2]), tolerance = 1e-12)
  expect_equal(a$w[3, ], replace(numeric(24), 1, 1),
      tolerance = testthat_tolerance())
  expect_equal(a$w[4, ], replace(numeric(24), 2, 1),
      tolerance = testthat_tolerance())
  expect_equal(a$tot, colSums(a$w), tolerance = 1e-12)
  # a fixed offset of +2 h moves the clock bins by two
  a2 <- aorwt(f[1], e[1], bw = 3600, nb = 24, origin = 0, off = 7200)
  expect_equal(a2$tot, ov(f[1] + 7200, e[1] + 7200), tolerance = 1e-12)
})

test_that("bnft() statistics are those of its help", {
  expect_identical(bdig(c(0.29, 123.4, -5, 0), nd = 2, sgn = "both")$dig,
                   c(29L, 12L, 50L, 0L))
  set.seed(3)
  d <- bdig(exp(runif(300, 0, 8)))$dig
  r <- bnft(d)
  o <- tabulate(d, 9)
  pd <- log10(1 + 1 / (1:9))
  ex <- 300 * pd
  x2 <- sum((o - ex)^2 / ex)
  expect_equal(r$obs$count, o, tolerance = testthat_tolerance())
  expect_equal(r$obs$exp, ex, tolerance = 1e-12)
  expect_equal(r$stat[["chisq"]], x2, tolerance = 1e-12)
  expect_equal(r$stat[["p"]], pchisq(x2, 8, lower.tail = FALSE),
               tolerance = 1e-10)
  expect_equal(r$stat[["mad"]], mean(abs(o / 300 - pd)), tolerance = 1e-12)
})

test_that("skp() splits at the maximum of the between sum of squares", {
  v <- c(1, 1.1, 0.9, 1.05, 5, 5.1, 4.9)
  r <- skp(v, s2 = 0.01, nsim = 99, seed = 1)
  sv <- sort(v)
  cs <- cumsum(sv - mean(sv))[1:6]
  b <- 7 * cs^2 / ((1:6) * (6:1))
  expect_identical(which.max(b), 4L)
  expect_identical(r, c(1L, 1L, 1L, 1L, 2L, 2L, 2L))
  # one tight group is not split
  expect_identical(skp(c(1, 1.01, 0.99), s2 = 1, nsim = 99, seed = 1),
                   rep(1L, 3))
})

test_that("rptc() applies the rule of its help", {
  r <- rptc(unit = c("b", "a", "a", "b", "b", "c"),
            year = c(2020, 2020, 2021, 2021, 2021, 2020),
            rep = c(12, 12, 11, 6, 12, 12), y0 = 2020, y1 = 2021,
            minrep = 11)
  expect_identical(r$unit, c("a", "b", "c"))
  expect_identical(r$const, c(TRUE, TRUE, FALSE))
})

test_that("rswp() and rshl() bounds are those of their help", {
  set.seed(4)
  d <- round(rnorm(25, 0.6), 1)
  d[2] <- 0
  dz <- d[d != 0]
  q <- rank(abs(dz))
  tt <- sum(q[dz > 0])
  s1 <- sum(q)
  s2 <- sum(q^2)
  gm <- c(1, 1.7, 3)
  pp <- gm / (1 + gm)
  pm <- 1 / (1 + gm)
  r <- rswp(d, gam = gm, alpha = 0.05)
  expect_equal(r$t, tt, tolerance = testthat_tolerance())
  up <- function(v) pnorm(v, lower.tail = FALSE)
  expect_equal(r$p$pup, up((tt - pp * s1) / sqrt(pp * pm * s2)),
               tolerance = 1e-12)
  expect_equal(r$p$plo, up((tt - pm * s1) / sqrt(pp * pm * s2)),
               tolerance = 1e-12)
  z <- qnorm(0.95)
  tm <- s1 - tt
  gc <- 2 * tt^2 / (2 * tt * tm + z^2 * s2 + z * sqrt(s2 * (z^2 * s2 +
                                                       4 * tt * tm)))
  expect_equal(r$gcrit, gc, tolerance = 1e-10)
  pg <- gc / (1 + gc)
  expect_equal(1 - pnorm((tt - pg * s1) / sqrt(pg * (1 - pg) * s2)), 0.05,
               tolerance = 1e-8)
  w <- outer(d, d, "+") / 2
  w <- sort(w[upper.tri(w, diag = TRUE)])
  mm <- length(w)
  hl <- function(a) (w[ceiling(a)] + w[floor(a) + 1]) / 2
  h <- rshl(d, gam = gm)
  expect_equal(h$hi, vapply(gm, function(g) hl(mm * g / (1 + g)),
      FUN.VALUE = 0),
      tolerance = testthat_tolerance())
  expect_equal(h$lo, vapply(gm, function(g) hl(mm / (1 + g)), FUN.VALUE = 0),
      tolerance = testthat_tolerance())
})

test_that("zgll() log-likelihood and posteriors are those of its help", {
  set.seed(5)
  x <- cbind(1, (1:5 - 3) / 2)
  z <- cbind(1, (1:5 - 3) / 2)
  y <- matrix(rpois(40, 2), 8)
  y[2, 3] <- NA
  y[4, 1] <- -1
  par <- rbind(c(0.2, 1), c(-0.3, 0.4), c(-1, 0), c(0.5, -0.5))
  pr <- c(0.3, 0.7)
  of <- matrix(log(runif(40, 0.5, 2)), 8)
  r <- zgll(y, x, z, par, pr, off = of)
  lk <- vapply(1:2, function(k) {
    vapply(1:8, function(i) {
      s <- 0
      for (t in 1:5) {
        v <- y[i, t]
        if (is.na(v) || v < 0) next
        et <- of[i, t] + sum(x[t, ] * par[1:2, k])
        lam <- exp(et)
        rho <- plogis(sum(z[t, ] * par[3:4, k]))
        s <- s + if (v == 0) log(rho + (1 - rho) * exp(-lam)) else
          log(1 - rho) + v * et - lam - lgamma(v + 1)
      }
      s
    }, FUN.VALUE = 0)
  }, FUN.VALUE = numeric(8))
  a <- sweep(exp(lk), 2, pr, "*")
  expect_equal(r$ll, sum(log(rowSums(a))), tolerance = 1e-12)
  expect_equal(unname(r$post), unname(a / rowSums(a)), tolerance = 1e-12)
  f <- zgem(y, x, z, par, pr, off = of, maxit = 30)
  expect_gte(f$ll, r$ll)
  g <- zgll(y, x, z, f$par, f$prob, off = of)
  expect_equal(f$ll, g$ll, tolerance = 1e-10)
})

test_that("mvtll() and one mvtem() step are those of its help", {
  set.seed(6)
  x <- cbind(1, 1:4)
  y <- array(rnorm(10 * 4 * 2), c(10, 4, 2))
  y[1:5, , 1] <- y[1:5, , 1] + 2
  y[3, 2, 2] <- NA
  b <- array(c(0, 0, 0, 0, 2, 0, 0, 0), c(2, 2, 2))
  s <- array(c(1, 0.2, 0.2, 1, 1.5, 0, 0, 1), c(2, 2, 2))
  pr <- c(0.4, 0.6)
  dn <- function(v, m, sg) {
    r <- v - m
    -0.5 * (2 * log(2 * pi) + log(det(sg)) + sum(r * solve(sg, r)))
  }
  lk <- vapply(1:2, function(k) {
    vapply(1:10, function(i) {
      sum(vapply(1:4, function(t) {
        v <- y[i, t, ]
        if (anyNA(v)) 0 else dn(v, drop(t(b[, , k]) %*% x[t, ]), s[, , k])
      }, FUN.VALUE = 0))
    }, FUN.VALUE = 0)
  }, FUN.VALUE = numeric(10))
  a <- sweep(exp(lk), 2, pr, "*")
  r <- mvtll(y, x, b, s, pr)
  expect_equal(r$ll, sum(log(rowSums(a))), tolerance = 1e-12)
  w <- a / rowSums(a)
  expect_equal(unname(r$post), unname(w), tolerance = 1e-12)
  f <- mvtem(y, x, b, s, pr, maxit = 1)
  expect_equal(f$prob, colMeans(w), tolerance = 1e-12)
  for (k in 1:2) {
    xx <- matrix(0, 2, 2)
    xy <- matrix(0, 2, 2)
    for (i in 1:10) for (t in 1:4) {
      v <- y[i, t, ]
      if (anyNA(v)) next
      xx <- xx + w[i, k] * tcrossprod(x[t, ])
      xy <- xy + w[i, k] * tcrossprod(x[t, ], v)
    }
    bk <- solve(xx, xy)
    ss <- matrix(0, 2, 2)
    den <- 0
    for (i in 1:10) for (t in 1:4) {
      v <- y[i, t, ]
      if (anyNA(v)) next
      e <- v - drop(t(bk) %*% x[t, ])
      ss <- ss + w[i, k] * tcrossprod(e)
      den <- den + w[i, k]
    }
    expect_equal(unname(f$beta[, , k]), unname(bk), tolerance = 1e-10)
    expect_equal(unname(f$sig[, , k]), unname(ss / den), tolerance = 1e-10)
  }
})

test_that("tfrp() with fixed parameters is the Poisson of its model", {
  par <- c(60, 0, 0.5, 0.1, 0.8, 0.8, 0.1, 0.1, 0.5, 0.5, 0.05, 0.05,
           0.6, 0.6, 3, 3, 0.5)
  r <- tfrp(par, deffect = FALSE, ymax = 15, nsim = 1)
  v <- 60 * 0.6 * ((1 - 0.1) * 0.2 * 0.5^2 + 0.1 * 0.9 * 0.95^2)
  expect_equal(r$prob$p, dpois(0:15, v), tolerance = 1e-8)
  expect_true(all(r$prob$se == 0))
})

test_that("lwss() equals stats::lowess() in input order", {
  set.seed(7)
  x <- round(runif(60, 0, 10), 1)
  y <- sin(x) + rnorm(60, 0, 0.3)
  y[5] <- 8
  l <- stats::lowess(x, y, f = 0.4, iter = 3)
  o <- order(x)
  expect_equal(lwss(x, y, f = 0.4)[o], l$y, tolerance = 1e-12)
})

test_that("chmb() follows the steps of its help", {
  set.seed(8)
  mk <- cumsum(rnorm(400))
  a <- mk[1:300] + rnorm(300, sd = 0.3)
  b <- mk[31:330] + rnorm(300, sd = 0.3)
  wo <- 60
  wv <- 15
  dt <- function(v) {
    n <- length(v)
    v <- v[max(1, round(0.01 * n)):round(0.99 * n)]
    m <- length(v)
    v - stats::lowess(seq_len(m), v, f = 0.25, iter = 3,
                      delta = 0.01 * (m - 1))$y
  }
  y1 <- dt(a)
  y2 <- dt(b)
  c1 <- length(y1) - wo + 1
  c2 <- length(y2) - wo + 1
  cm <- outer(1:c1, 1:c2, Vectorize(function(i, j) {
    cor(y1[i:(i + wo - 1)], y2[j:(j + wo - 1)])
  }))
  bi <- which(cm == max(cm), arr.ind = TRUE)[1, ]
  r0 <- bi[2]
  c0 <- bi[1]
  nr <- length(y2) - wv + 1
  nc <- length(y1) - wv + 1
  wc <- function(r, c) cor(y2[r:(r + wv - 1)], y1[c:(c + wv - 1)])
  sv <- dv <- numeric(0)
  r <- r0 + wo - wv
  cc <- c0 + wo - wv
  while (r + wv < nr && cc + wv < nc) {
    r <- r + wv
    cc <- cc + wv
    sv <- c(sv, wc(r, cc))
  }
  r <- r0
  cc <- c0
  while (r - wv > 0 && cc - wv > 0) {
    r <- r - wv
    cc <- cc - wv
    sv <- c(sv, wc(r, cc))
  }
  r <- r0 + wo - wv
  cc <- c0
  while (r + wv < nr && cc - wv > 0) {
    r <- r + wv
    cc <- cc - wv
    dv <- c(dv, wc(r, cc))
  }
  r <- r0
  cc <- c0 + wo - wv
  while (r - wv > 0 && cc + wv < nc) {
    r <- r - wv
    cc <- cc + wv
    dv <- c(dv, wc(r, cc))
  }
  ns <- length(sv)
  nd <- length(dv)
  nn <- ns + nd
  rk <- rank(c(sv, dv))
  w <- sum(rk[1:ns])
  vr <- ns * nd / (nn * (nn - 1)) * sum(rk^2) -
    ns * nd * (nn + 1)^2 / (4 * (nn - 1))
  u <- (w - ns * (nn + 1) / 2) / sqrt(vr)
  h <- chmb(a, b, wopt = wo, wval = wv)
  expect_equal(unname(h[c("nsame", "ndiff")]), c(ns, nd),
      tolerance = testthat_tolerance())
  expect_equal(h[["u"]], u, tolerance = 1e-8)
  expect_equal(h[["p"]], 1 - pnorm(u), tolerance = 1e-8)
})

test_that("gstr() statistics are those of its help", {
  set.seed(9)
  cn <- matrix(rpois(30, 3), 5)
  ex <- matrix(runif(30, 0.5, 1), 5)
  ex[1, 1] <- 0
  g <- gstr(cn, ex, rad = 1.5)
  ok <- ex > 0
  xs <- cn[ok]
  m <- length(xs)
  xb <- mean(xs)
  s <- sqrt(mean(xs^2) - xb^2)
  nt <- sum(xs)
  rc <- which(ok, arr.ind = TRUE)
  for (q in c(2, 7, 13, 30)) {
    i <- arrayInd(q, dim(cn))
    nb <- abs(rc[, 1] - i[1]) <= 1 & abs(rc[, 2] - i[2]) <= 1
    w <- sum(nb)
    gi <- sum(xs[nb])
    expect_equal(g$gz[q], (gi - w * xb) /
                   (s * sqrt((m * w - w^2) / (m - 1))), tolerance = 1e-12)
    p <- sum(ex[ok][nb]) / sum(ex[ok])
    expect_equal(g$ze[q], (gi - nt * p) / sqrt(nt * p * (1 - p)),
                 tolerance = 1e-12)
    pe <- min(1, 2 * min(pbinom(gi, nt, p),
                         pbinom(gi - 1, nt, p, lower.tail = FALSE)))
    expect_equal(g$pe[q], pe, tolerance = 1e-10)
  }
  expect_true(is.nan(g$gz[1]))
  expect_equal(g$qz[-1], p.adjust(g$pz[-1], "BH"), tolerance = 1e-12)
})

test_that("sptst() differences and global summary are those of its help", {
  set.seed(10)
  a <- rpois(20, 8)
  b <- rpois(20, 8)
  b[3] <- 30
  a[5] <- NA
  a[7] <- 0
  b[7] <- 0
  r <- sptst(a, b, nboot = 99, seed = 2, alpha = 0.1)
  u <- !is.na(a) & !is.na(b)
  na <- sum(a[u])
  nb <- sum(b[u])
  expect_equal(r$units$diff[u], 100 * (b[u] / nb - a[u] / na),
               tolerance = 1e-12)
  el <- u & (a + b > 0)
  e <- sum(el)
  f <- sum(r$units$p[el] <= 0.1)
  s <- 1 - f / e
  expect_equal(r$glob[["elig"]], e, tolerance = testthat_tolerance())
  expect_equal(r$glob[["s"]], s, tolerance = 1e-12)
  expect_equal(r$glob[["z"]], (s - 0.9) / sqrt(0.1 * 0.9 / e),
               tolerance = 1e-12)
  expect_equal(r$glob[["p"]], pbinom(f - 1, e, 0.1, lower.tail = FALSE),
               tolerance = 1e-12)
})
