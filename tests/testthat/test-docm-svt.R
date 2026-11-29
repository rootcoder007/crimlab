# The scaling functions recomputed in R from the algorithms their help
# pages state, and compared with the functions.

test_that("cmdsf() coordinates, fit and stress are those of its help", {
  set.seed(4)
  d <- as.matrix(dist(matrix(rnorm(24), 8)))
  n <- 8
  h <- diag(n) - 1 / n
  b <- -0.5 * h %*% d^2 %*% h
  e <- eigen(b, symmetric = TRUE)
  u <- e$vectors[, 1:2]
  for (k in 1:2) if (u[which.max(abs(u[, k])), k] < 0) u[, k] <- -u[, k]
  x <- u %*% diag(sqrt(pmax(e$values[1:2], 0)))
  f <- cmdsf(d)
  expect_equal(unname(f$coords), unname(x), tolerance = 1e-8)
  expect_equal(f$fit, sum(pmax(e$values[1:2], 0)) / sum(abs(e$values)),
               tolerance = 1e-10)
  dh <- as.matrix(dist(x))
  p <- d > 0
  expect_equal(f$stress, sqrt(sum((dh - d)[p]^2) / sum(d[p]^2)),
               tolerance = 1e-8)
  expect_equal(abs(unname(f$coords)), abs(unname(cmdscale(d, 2))),
               tolerance = 1e-8)
})

test_that("nmdsf() follows the steps of its help", {
  set.seed(5)
  d <- as.matrix(dist(matrix(rnorm(21), 7)))
  d <- round(d, 1)
  n <- 7
  set.seed(42)
  x <- matrix(rnorm(n * 2), n)
  up <- which(upper.tri(d), arr.ind = TRUE)
  up <- up[order(up[, 2], up[, 1]), ]
  o <- order(d[up])
  for (it in 1:3) {
    dx <- as.matrix(dist(x))
    dc <- dx[up]
    dh <- numeric(length(dc))
    dh[o] <- isoreg(dc[o])$yf
    m <- matrix(0, n, n)
    m[up] <- dh
    m <- m + t(m)
    bm <- -m / dx
    diag(bm) <- 0
    diag(bm) <- -rowSums(bm)
    st <- sqrt(sum((dc - dh)^2) / sum(dc^2))
    x <- bm %*% x / n
  }
  f <- nmdsf(d, maxit = 3, tol = 0)
  expect_equal(unname(f$coords), unname(x), tolerance = 1e-8)
  expect_equal(f$stress, st, tolerance = 1e-8)
  expect_false(f$conv)
})

test_that("optcls() sweeps and error counts are those of its help", {
  set.seed(6)
  v <- outer(rnorm(12), rnorm(9), ">") * 1
  v[3, 2] <- NA
  v[, 9] <- 1
  ocerr <- function(p, y) {
    o <- order(p, y)
    p <- p[o]
    y <- y[o]
    n <- length(y)
    ny <- sum(y)
    best <- min(ny, n - ny)
    for (k in seq_len(n - 1)) {
      if (p[k] == p[k + 1]) next
      up <- sum(y[1:k]) + sum(1 - y[(k + 1):n])
      best <- min(best, up, n - up)
    }
    c(best, min(ny, n - ny))
  }
  set.seed(3)
  best <- Inf
  for (r in 1:2) {
    x <- matrix(rnorm(12), 12, 1)
    nr <- matrix(0, 9, 1)
    for (k in 1:4) {
      for (j in 1:9) {
        yv <- which(v[, j] == 1)
        nv <- which(v[, j] == 0)
        if (!length(yv) || !length(nv)) next
        g <- colMeans(x[yv, , drop = FALSE]) - colMeans(x[nv, , drop = FALSE])
        if (sqrt(sum(g^2)) > 0) nr[j, ] <- g / sqrt(sum(g^2))
      }
      s <- ifelse(v == 1, 1, -1)
      s[is.na(s)] <- 0
      # votes whose normal is still 0 are left out of the mean
      cnt <- (!is.na(v)) %*% (rowSums(abs(nr)) > 0)
      x <- ifelse(cnt > 0, (s %*% nr) / cnt, 0)
    }
    e <- sapply(1:9, function(j) {
      i <- !is.na(v[, j])
      ocerr(drop(x[i, , drop = FALSE] %*% nr[j, ]), v[i, j])
    })
    if (sum(e[1, ]) < best) {
      best <- sum(e[1, ])
      ref <- list(x = x, nr = nr, te = sum(e[1, ]), ne = sum(e[2, ]))
    }
  }
  f <- optcls(v, maxit = 4, nstart = 2, seed = 3)
  expect_equal(unname(f$ideal), unname(ref$x), tolerance = 1e-10)
  expect_equal(unname(f$normals), ref$nr, tolerance = 1e-10)
  expect_identical(f$errors, as.integer(ref$te))
  expect_identical(f$null, as.integer(ref$ne))
  expect_equal(f$pre, (ref$ne - ref$te) / ref$ne, tolerance = 1e-12)
})

test_that("mlsmu() and smunf() take the steps of their help", {
  set.seed(7)
  d <- matrix(runif(24), 6, 4)
  d[2, 3] <- NA
  o <- !is.na(d)
  dist2 <- function(a, b) {
    sqrt(outer(rowSums(a^2), rowSums(b^2), "+") - 2 * a %*% t(b))
  }
  st <- function(a, b) sum(((dist2(a, b) - d)^2)[o])
  # mlsmu: one start, three sweeps of the majorisation steps
  mstep <- function(p, q, dl) {
    for (i in seq_len(nrow(p))) {
      j <- which(!is.na(dl[i, ]))
      e <- -sweep(q[j, , drop = FALSE], 2, p[i, ])
      r <- sqrt(rowSums(e^2))
      f <- ifelse(r > 0, dl[i, j] / r, 0)
      p[i, ] <- colMeans(q[j, , drop = FALSE] + f * e)
    }
    p
  }
  set.seed(42)
  xr <- matrix(rnorm(12), 6)
  xs <- matrix(rnorm(8), 4)
  s <- st(xr, xs)
  for (it in 1:3) {
    xr <- mstep(xr, xs, d)
    xs <- mstep(xs, xr, t(d))
    s <- c(s, st(xr, xs))
  }
  m0 <- colMeans(rbind(xr, xs))
  m <- mlsmu(d, nstart = 1, maxit = 3, tol = 0)
  expect_equal(unname(m$xr), unname(sweep(xr, 2, m0)), tolerance = 1e-10)
  expect_equal(unname(m$xs), unname(sweep(xs, 2, m0)), tolerance = 1e-10)
  expect_equal(m$stress, s[4], tolerance = 1e-10)
  expect_equal(unfstr(m$xr, m$xs, d)$stress, m$stress, tolerance = 1e-10)
  # the defining property: the stress never increases
  expect_true(all(diff(s) <= 1e-12))
  sm <- vapply(1:25, function(t) mlsmu(d, nstart = 1, maxit = t,
                                       tol = 0)$stress, 0)
  expect_true(all(diff(sm) <= 1e-12 * sm[-25]))
  expect_false(m$conv)
  expect_true(mlsmu(d, nstart = 1, maxit = 5000, tol = 1e-8)$conv)
  # smunf: three Guttman transforms with V^+ (missing cell weight 0)
  set.seed(42)
  x <- rbind(matrix(rnorm(12), 6), matrix(rnorm(8), 4))
  w <- matrix(0, 10, 10)
  w[1:6, 7:10] <- o
  w[7:10, 1:6] <- t(o)
  dd <- matrix(0, 10, 10)
  dd[1:6, 7:10] <- ifelse(o, d, 0)
  dd[7:10, 1:6] <- t(dd[1:6, 7:10])
  vm <- diag(rowSums(w)) - w
  sv <- svd(vm)
  k <- sv$d > 10 * sv$d[1] * .Machine$double.eps
  vp <- sv$v[, k] %*% (t(sv$u[, k]) / sv$d[k])
  su <- st(x[1:6, ], x[7:10, ])
  for (it in 1:3) {
    dx <- as.matrix(dist(x))
    bm <- ifelse(dx > 1e-12, -w * dd / dx, 0)
    diag(bm) <- 0
    diag(bm) <- -rowSums(bm)
    x <- vp %*% bm %*% x
    su <- c(su, st(x[1:6, ], x[7:10, ]))
  }
  u <- smunf(d, maxit = 3, tol = 0)
  expect_equal(unname(rbind(u$xr, u$xs)), unname(x), tolerance = 1e-8)
  expect_equal(u$stress, su[4], tolerance = 1e-10)
  expect_true(all(diff(su) <= 1e-12))
  su <- vapply(1:25, function(t) smunf(d, maxit = t, tol = 0)$stress, 0)
  expect_true(all(diff(su) <= 1e-12 * su[-25]))
  expect_identical(ipsrec(u$xr, u$xs)$ideal, u$xr)
  # missing and negative cells
  d[3, ] <- NA
  expect_error(mlsmu(d), "row 3 \\(a respondent\\) has no observed")
  expect_error(smunf(d), "row 3 \\(a respondent\\) has no observed")
  expect_error(smunf(-abs(d[-3, ])), "finite non-negative")
})

test_that("nompr(), irtpst() and anchv() are the formulas of their help", {
  x <- c(0.2, -0.4)
  zy <- c(0.5, 0.1)
  zn <- c(-0.3, 0.6)
  w <- c(1, 0.5)
  u <- function(z) exp(-0.5 * sum(w^2 * (x - z)^2))
  expect_equal(nompr(x, zy, zn, beta = 7, w = w)$prob,
               plogis(7 * (u(zy) - u(zn))), tolerance = 1e-12)
  set.seed(8)
  ch <- array(rnorm(50 * 4 * 2), c(50, 4, 2))
  st <- ch
  for (s in 1:50) for (k in 1:2) {
    st[s, , k] <- (ch[s, , k] - mean(ch[s, , k])) / sd(ch[s, , k])
  }
  p <- irtpst(ch)
  expect_equal(unname(p$mean), apply(st, 2:3, mean), tolerance = 1e-12)
  expect_equal(unname(p$sd), apply(st, 2:3, sd), tolerance = 1e-12)
  expect_equal(unname(p$lo), apply(st, 2:3, quantile, 0.025, names = FALSE),
               tolerance = 1e-12)
  expect_equal(unname(p$hi), apply(st, 2:3, quantile, 0.975, names = FALSE),
               tolerance = 1e-12)
  y <- c(3, 1, NA, 5, 2)
  v <- rbind(c(2, 4, 1), c(NA, 3, NA), c(1, 2, 3), c(5, 5, 4), c(3, 1, NA))
  k <- 5
  th <- t(apply(v, 1, function(r) {
    r <- sort(r[!is.na(r)])
    m <- length(r)
    if (m < 2) return(seq(1, k, length.out = k - 1))
    r[pmin(floor((seq_len(k - 1) - 1) * m / (k - 1)) + 1, m)]
  }))
  a <- anchv(y, v, ncat = k)
  expect_equal(unname(a$thresh), th, tolerance = 0)
  expect_identical(as.numeric(a$scores),
                   ifelse(is.na(y), NA, rowSums(th <= y)))
  expect_equal(a$dif, apply(th, 2, sd), tolerance = 1e-12)
  expect_identical(as.integer(a$order),
                   order(colMeans(v, na.rm = TRUE)))
})

test_that("indscl() and scboot() take the steps of their help", {
  set.seed(9)
  dl <- lapply(1:2, function(i) as.matrix(dist(matrix(rnorm(10), 5))))
  x <- unname(cmdsf((dl[[1]] + dl[[2]]) / 2, 2)$coords)
  w <- matrix(1, 2, 2)
  for (it in 1:2) {
    for (k in 1:2) for (s in 1:2) {
      a <- sqrt(outer(x[, s], x[, s], "-")^2 + 1e-12)
      w[k, s] <- max(sum(dl[[k]] * a) / (sum(a^2) + 1e-12), 0.01)
    }
    for (j in 1:5) for (s in 1:2) {
      nu <- sum(vapply(1:2, function(k) {
        w[k, s] * sum(dl[[k]][j, -j] * x[-j, s])
      }, 0))
      x[j, s] <- nu / sum(4 * (w[, s]^2 + 1e-12))
    }
  }
  st <- sum(vapply(1:2, function(k) {
    sum((dl[[k]] - as.matrix(dist(x %*% diag(sqrt(w[k, ])))))^2)
  }, 0))
  f <- indscl(dl, maxit = 2, tol = 0)
  expect_equal(unname(f$config), x, tolerance = 1e-8)
  expect_equal(unname(f$weights), w, tolerance = 1e-8)
  expect_equal(f$stress, st, tolerance = 1e-8)
  set.seed(10)
  z <- matrix(rnorm(60), 15, 4) + rep(1:4, each = 15)
  set.seed(11)
  bs <- t(vapply(1:6, function(b) {
    amscal(z[sample.int(15, 15, replace = TRUE), ])$zhat
  }, numeric(4)))
  sb <- scboot(z, nboot = 6, seed = 11)
  expect_equal(sb$se, apply(bs, 2, sd), tolerance = 1e-10)
  expect_equal(sb$mean, colMeans(bs), tolerance = 1e-10)
  expect_equal(sb$lo, apply(bs, 2, quantile, 0.025, names = FALSE),
               tolerance = 1e-10)
  expect_equal(sb$hi, apply(bs, 2, quantile, 0.975, names = FALSE),
               tolerance = 1e-10)
})
