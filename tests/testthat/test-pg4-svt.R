# The closed-form scaling pages of R/svt.R recomputed in R.

test_that("votagr() is the share of common votes cast alike", {
  set.seed(1)
  v <- matrix(rbinom(48, 1, 0.5), 6)
  v[2, 3] <- NA
  v[5, 1:4] <- NA
  r <- votagr(v)
  for (i in 1:6) for (j in 1:6) {
    m <- !is.na(v[i, ]) & !is.na(v[j, ])
    expect_equal(r$agree[i, j], mean(v[i, m] == v[j, m]),
        tolerance = testthat_tolerance())
  }
  expect_equal(r$mean, mean(r$agree[upper.tri(r$agree)]), tolerance = 1e-14)
})

test_that("amscal() is the eigenvector of its help", {
  set.seed(2)
  tr <- c(-1, -0.3, 0.2, 0.8, 1.4)
  z <- t(vapply(1:25, function(i) {
    3 + rnorm(1) + runif(1, 0.5, 1.5) * tr + rnorm(5, 0, 0.2)
  }, numeric(5)))
  a <- matrix(0, 5, 5)
  for (i in 1:25) {
    x <- cbind(1, z[i, ])
    a <- a + diag(5) - x %*% solve(crossprod(x), t(x))
  }
  h <- diag(5) - 1 / 5
  e <- eigen(h %*% a %*% h, symmetric = TRUE)
  u <- e$vectors[, which.min(ifelse(abs(colSums(e$vectors)) > 1e-8, Inf,
                                    e$values))]
  u <- (u - mean(u)) / sd(u)
  if (u[1] > 0) u <- -u
  r <- amscal(z)
  expect_equal(unname(r$zhat), u, tolerance = 1e-8)
  b <- coef(lm(z[3, ] ~ u))
  expect_equal(c(r$alpha[3], r$beta[3]), unname(b), tolerance = 1e-8)
})

test_that("dblctr(), mdsfit() and unfstr() are their closed forms", {
  set.seed(3)
  d <- as.matrix(dist(matrix(rnorm(12), 6)))
  h <- diag(6) - 1 / 6
  expect_equal(unname(dblctr(d)$B), -0.5 * h %*% d^2 %*% h,
               tolerance = 1e-12)
  ev <- c(5, 2, -0.5, 0.1)
  f <- mdsfit(ev)
  expect_equal(f$fit, pmax(ev, 0) / sum(abs(ev)), tolerance = 1e-14)
  expect_equal(f$cumfit, cumsum(pmax(ev, 0) / sum(abs(ev))),
               tolerance = 1e-14)
  xr <- matrix(rnorm(8), 4)
  xs <- matrix(rnorm(6), 3)
  dd <- matrix(runif(12), 4)
  dd[2, 2] <- NA
  w <- matrix(runif(12), 4)
  dx <- sqrt(outer(xr[, 1], xs[, 1], "-")^2 + outer(xr[, 2], xs[, 2], "-")^2)
  expect_equal(unfstr(xr, xs, dd, w)$stress,
               sum((w * (dx - dd)^2)[!is.na(dd)]), tolerance = 1e-12)
})

test_that("nomutl() and nomll() are the NOMINATE formulas", {
  set.seed(4)
  x <- matrix(runif(10, -1, 1), 5)
  zy <- matrix(runif(6, -1, 1), 3)
  zn <- matrix(runif(6, -1, 1), 3)
  w <- c(1, 0.6)
  u <- function(z) {
    15 * exp(-0.5 * (outer(x[, 1], z[, 1], "-")^2 * w[1]^2 +
                       outer(x[, 2], z[, 2], "-")^2 * w[2]^2))
  }
  r <- nomutl(x, zy, zn, beta = 15, w = w)
  expect_equal(unname(r$udiff), u(zy) - u(zn), tolerance = 1e-12)
  expect_equal(unname(r$prob), plogis(u(zy) - u(zn)), tolerance = 1e-12)
  v <- matrix(rbinom(15, 1, 0.5), 5)
  v[1, 1] <- NA
  q <- pmin(pmax(plogis(u(zy) - u(zn)), 1e-10), 1 - 1e-10)
  l <- nomll(v, x, zy, zn, beta = 15, w = w)
  ok <- !is.na(v)
  expect_equal(l$loglik, sum((v * log(q) + (1 - v) * log(1 - q))[ok]),
               tolerance = 1e-12)
  expect_equal(l$correct, sum(((v == 1 & q > 0.5) | (v == 0 & q < 0.5))[ok]),
      tolerance = testthat_tolerance())
})

test_that("procrs() is the proper orthogonal Procrustes rotation", {
  set.seed(5)
  tg <- matrix(rnorm(20), 10)
  th <- 0.7
  x <- tg %*% matrix(c(cos(th), sin(th), -sin(th), cos(th)), 2) + 3 +
    matrix(rnorm(20, 0, 0.05), 10)
  xc <- scale(x, scale = FALSE)
  tc <- scale(tg, scale = FALSE)
  s <- svd(crossprod(xc, tc))
  rr <- s$u %*% diag(c(1, sign(det(s$u %*% t(s$v))))) %*% t(s$v)
  r <- procrs(x, tg)
  expect_equal(unname(r$rotation), rr, tolerance = 1e-10)
  expect_equal(unname(r$rotated), unname(sweep(xc %*% rr, 2, colMeans(tg),
                                                "+")), tolerance = 1e-10)
})

test_that("irtlik() is the clamped probit log-likelihood", {
  set.seed(6)
  x <- matrix(rnorm(8), 8)
  a <- rnorm(5)
  b <- matrix(rnorm(5), 5)
  v <- matrix(rbinom(40, 1, 0.5), 8)
  v[3, 2] <- NA
  p <- pmin(pmax(pnorm(x %*% t(b) - matrix(a, 8, 5, byrow = TRUE)), 1e-10),
            1 - 1e-10)
  r <- irtlik(v, x, a, b)
  ok <- !is.na(v)
  expect_equal(r$loglik, sum((v * log(p) + (1 - v) * log(1 - p))[ok]),
               tolerance = 1e-12)
  expect_equal(r$accuracy, mean(((v == 1 & p > 0.5) |
                                   (v == 0 & p < 0.5))[ok]),
               tolerance = 1e-14)
})

test_that("nrmvec() and cutlns() are their closed forms", {
  set.seed(7)
  x <- matrix(rnorm(40), 20)
  y <- 1 + 2 * x[, 1] - x[, 2] + rnorm(20, 0, 0.3)
  y[4] <- NA
  f <- lm(y ~ x)
  b <- coef(f)[2:3]
  r <- nrmvec(x, y)
  expect_equal(unname(r$normal), unname(b / sqrt(sum(b^2))),
               tolerance = 1e-10)
  expect_equal(r$radians, unname(atan2(b[2], b[1])), tolerance = 1e-10)
  expect_equal(r$r2, summary(f)$r.squared, tolerance = 1e-10)
  nm <- rbind(c(0.6, 0.8), c(1, 0))
  cl <- cutlns(nm, c(0.2, 0.3), xlim = c(-1, 1))
  expect_equal(unname(cl$ends[1, ]), c(-1, (0.2 + 0.6) / 0.8, 1,
                                       (0.2 - 0.6) / 0.8), tolerance = 1e-12)
})

test_that("smacf() makes the Guttman transform of its help", {
  set.seed(8)
  d <- as.matrix(dist(matrix(rnorm(14), 7)))
  x0 <- matrix(rnorm(14), 7)
  w <- matrix(1, 7, 7)
  diag(w) <- 0
  v <- diag(rowSums(w)) - w
  dx <- as.matrix(dist(x0))
  bm <- -w * d / ifelse(dx > 0, dx, Inf)
  diag(bm) <- -rowSums(bm)
  # the pseudo-inverse of V = 7 I - 11' is (I - 11' / 7) / 7
  x1 <- ((diag(7) - 1 / 7) / 7) %*% bm %*% x0
  r <- smacf(d, init = x0, maxit = 1, tol = 0)
  expect_equal(unname(r$coords), x1, tolerance = 1e-8)
})
