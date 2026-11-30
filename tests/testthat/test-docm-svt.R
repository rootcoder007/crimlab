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
    e <- vapply(1:9, function(j) {
      i <- !is.na(v[, j])
      ocerr(drop(x[i, , drop = FALSE] %*% nr[j, ]), v[i, j])
    }, FUN.VALUE = numeric(2))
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
  sm <- vapply(1:25, function(t) {
    mlsmu(d, nstart = 1, maxit = t, tol = 0)$stress
  }, 0)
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
  expect_equal(unname(p$mean), colMeans(st), tolerance = 1e-12)
  expect_equal(unname(p$sd), apply(st, 2:3, sd), tolerance = 1e-12)
  expect_equal(unname(p$lo), apply(st, 2:3, quantile, 0.025, names = FALSE),
               tolerance = 1e-12)
  expect_equal(unname(p$hi), apply(st, 2:3, quantile, 0.975, names = FALSE),
               tolerance = 1e-12)
  # anchv: the thirteen cases of two vignettes, Wand, King and Lau (2011),
  # Table 1: z1 < z2 (2, 4), z1 = z2 (3, 3), z1 > z2 (4, 2)
  y <- c(1:5, 2:4, 1:5)
  v <- rbind(matrix(c(2, 4), 5, 2, byrow = TRUE),
             matrix(c(3, 3), 3, 2, byrow = TRUE),
             matrix(c(4, 2), 5, 2, byrow = TRUE))
  a <- anchv(y, v, ncat = 5)
  expect_identical(a$cs, c(1:5, 1L, 2L, 5L, 1L, 1L, 1L, 2L, 5L))
  expect_identical(a$ce, c(1:5, 1L, 4L, 5L, 1L, 4L, 5L, 5L, 5L))
  expect_identical(a$scores,
                   c(1:5, 1L, NA, 5L, 1L, NA, NA, NA, 5L))
  expect_identical(a$incons, rep(c(FALSE, TRUE), c(5, 8)))
  # three vignettes, missing values, the order by mean rating
  y <- c(3, 1, NA, 5, 2)
  v <- rbind(c(2, 4, 1), c(NA, 3, NA), c(1, 2, 3), c(5, 5, 4), c(3, 1, 4))
  a <- anchv(y, v, ncat = 5)
  cc <- function(y, z) {
    h <- c(y < z[1], rbind(y == z, c(z[-3] < y & y < z[-1], y > z[3])))
    range(which(h))
  }
  ref <- rbind(cc(3, v[1, ]), NA, NA, cc(5, v[4, ]), cc(2, v[5, ]))
  expect_identical(a$cs, as.integer(ref[, 1]))
  expect_identical(a$ce, as.integer(ref[, 2]))
  expect_identical(as.integer(a$order), order(colMeans(v, na.rm = TRUE)))
  expect_error(anchv(c(1, 6), v[1:2, ], ncat = 5), "row 2 does not")
  expect_error(anchv(c(1, 2.5), v[1:2, ], ncat = 5), "whole ratings")
})

test_that("indscl() takes the CANDECOMP steps of its help", {
  set.seed(9)
  dl <- lapply(1:3, function(i) as.matrix(dist(matrix(rnorm(12), 6))))
  n <- 6
  h <- diag(n) - 1 / n
  bl <- lapply(dl, function(d) -0.5 * h %*% d^2 %*% h)
  e <- eigen(Reduce(`+`, bl) / 3, symmetric = TRUE)
  x <- e$vectors[, 1:2] %*% diag(sqrt(e$values[1:2]))
  y <- x
  w <- matrix(1, 3, 2)
  loss <- function(x, y, w) {
    sum(vapply(1:3, function(k) {
      sum((bl[[k]] - x %*% diag(w[k, ]) %*% t(y))^2)
    }, 0))
  }
  sm <- function(y, w) {
    Reduce(`+`, lapply(1:3, function(k) bl[[k]] %*% y %*% diag(w[k, ])))
  }
  wfit <- function(x, y) {
    t(solve(crossprod(x) * crossprod(y),
            vapply(1:3, function(k) colSums(x * (bl[[k]] %*% y)), c(0, 0))))
  }
  hs <- NULL
  for (it in 1:4) {
    x <- sm(y, w) %*% solve(crossprod(y) * crossprod(w))
    y <- sm(x, w) %*% solve(crossprod(x) * crossprod(w))
    w <- wfit(x, y)
    hs <- c(hs, loss(x, y, w))
  }
  x <- sweep(x, 2, sqrt(colSums(x^2) / n), "/")
  x <- sweep(x, 2, sign(x[cbind(apply(abs(x), 2, which.max), 1:2)]), "*")
  w <- wfit(x, x)
  f <- indscl(dl, maxit = 4, tol = 0)
  expect_equal(f$hist, hs, tolerance = 1e-10)
  expect_equal(unname(f$config), x, tolerance = 1e-8)
  expect_equal(unname(f$weights), w, tolerance = 1e-8)
  expect_equal(f$strain, loss(x, x, w) / sum(unlist(bl)^2),
               tolerance = 1e-10)
  st <- sum(vapply(1:3, function(k) {
    sum((dl[[k]] - as.matrix(dist(x %*% diag(sqrt(pmax(w[k, ], 0))))))^2)
  }, 0))
  expect_equal(f$stress, st, tolerance = 1e-10)
  expect_false(f$conv)
  # the defining property: the loss never increases
  g <- indscl(dl, maxit = 200, tol = 0)
  hg <- g$hist
  expect_true(all(diff(hg) <= 1e-12 * hg[-length(hg)]))
  # an exact weighted Euclidean structure is recovered: X W_k X' = B_k
  x0 <- scale(matrix(rnorm(16), 8), scale = FALSE)
  w0 <- rbind(c(1, 0.5), c(0.3, 2), c(1.5, 1.5))
  d0 <- lapply(1:3, function(k) {
    as.matrix(dist(x0 %*% diag(sqrt(w0[k, ]))))
  })
  r <- indscl(d0, maxit = 5000, tol = 1e-14)
  h8 <- diag(8) - 1 / 8
  for (k in 1:3) {
    expect_equal(unname(r$config %*% diag(r$weights[k, ]) %*% t(r$config)),
                 unname(-0.5 * h8 %*% d0[[k]]^2 %*% h8), tolerance = 1e-6)
  }
  expect_lt(r$strain, 1e-10)
  expect_error(indscl(list(dl[[1]], dl[[2]] + upper.tri(dl[[2]]))),
               "symmetric")
})

test_that("scboot() takes the steps of its help", {
  set.seed(10)
  z <- matrix(rnorm(60), 15, 4) + rep(1:4, each = 15)
  set.seed(11)
  bs <- t(vapply(1:6, function(b) {
    amscal(z[sample.int(15, 15, replace = TRUE), ])$zhat
  }, numeric(4)))
  sb <- scboot(z, nboot = 6, seed = 11, align = FALSE)
  expect_no_error(drw(plot(sb)))
  expect_equal(sb$se, apply(bs, 2, sd), tolerance = 1e-10)
  expect_equal(sb$mean, colMeans(bs), tolerance = 1e-10)
  expect_equal(sb$lo, apply(bs, 2, quantile, 0.025, names = FALSE),
               tolerance = 1e-10)
  expect_equal(sb$hi, apply(bs, 2, quantile, 0.975, names = FALSE),
               tolerance = 1e-10)
})
