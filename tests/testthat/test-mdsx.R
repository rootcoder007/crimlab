# udscl(), asymds(), addcst() and cmdsf()$ev, each against a plain R
# computation from the definition or a printed result.

test_that("udscl(exact = TRUE) attains the minimum over every order", {
  set.seed(3)
  D <- as.matrix(dist(matrix(runif(12), 6)))
  u <- udscl(D, exact = TRUE)
  # every order: x = V^+ s with equal weights is s / n (s sums to 0)
  n <- 6
  st <- function(x) sum((D - abs(outer(x, x, "-")))[upper.tri(D)]^2)
  perm <- function(v) {
    if (length(v) == 1L) return(list(v))
    do.call(c, lapply(seq_along(v), function(i) {
      lapply(perm(v[-i]), function(p) c(v[i], p))
    }))
  }
  best <- Inf
  for (o in perm(1:6)) {
    r <- order(o)
    s <- vapply(1:n, function(i) sum(D[i, ] * sign(r[i] - r)), 0)
    best <- min(best, st(s / n))
  }
  expect_equal(u$stress, best, tolerance = 1e-10)
  expect_equal(u$stress, st(u$coords), tolerance = 1e-10)
  expect_equal(u$nstress, u$stress / sum(D[upper.tri(D)]^2),
               tolerance = 1e-12)
  # the pairwise-interchange search finds it here too
  expect_equal(udscl(D)$stress, best, tolerance = 1e-10)
})

test_that("udscl() recovers points on a line", {
  x <- c(0, 0.7, 2, 2.4, 5, 9)
  D <- abs(outer(x, x, "-"))
  u <- udscl(D, nstart = 3)
  y <- u$coords * sign(cor(u$coords, x))
  expect_equal(y, x - mean(x), tolerance = 1e-10)
  expect_lt(u$stress, 1e-20)
  o <- as.integer(u$order)
  expect_true(identical(o, 1:6) || identical(o, 6:1))
  expect_length(u$starts, 4L)
})

test_that("udscl() refuses what it cannot do", {
  D <- as.matrix(dist(1:11))
  expect_error(udscl(D, exact = TRUE), "at most 10")
  expect_error(udscl(D[1:4, 1:4], w = diag(3)), "4 by 4")
})

test_that("asymds(\"gower\") reproduces Borg and Groenen eq. 23.4", {
  P <- matrix(c(92, 5, 4, 8, 4, 84, 38, 62, 6, 37, 87, 17, 13, 31, 17, 88),
              4)
  g <- asymds(P)
  expect_equal(round(g$sv, 2), c(15.72, 0.91))
  expect_equal(g$N[2, 4], -15.5)
  expect_equal(g$M[2, 4], 46.5)
  M <- (P + t(P)) / 2
  N <- (P - t(P)) / 2
  diag(M) <- 0
  expect_equal(g$M, M, tolerance = testthat_tolerance())
  expect_equal(g$N, N, tolerance = testthat_tolerance())
  o <- row(P) != col(P)
  expect_equal(g$sstot, sum(P[o]^2), tolerance = testthat_tolerance())
  expect_equal(g$sstot, g$sssym + g$ssskew, tolerance = 1e-12)
  # all bimensions together give N: n_ij = x_i1 x_j2 - x_i2 x_j1
  X <- g$coords
  R <- outer(X[, 1], X[, 2]) - outer(X[, 2], X[, 1]) +
    outer(X[, 3], X[, 4]) - outer(X[, 4], X[, 3])
  expect_equal(R, N, tolerance = 1e-10)
  expect_equal(sum(g$share), 1, tolerance = 1e-12)
  expect_equal(g$sv, svd(N)$d[c(1, 3)], tolerance = 1e-10)
})

test_that("asymds(\"slide\") recovers a slide vector", {
  set.seed(2)
  x <- matrix(rnorm(16), 8)
  zz <- c(0.6, -0.3)
  P <- as.matrix(dist(rbind(sweep(x, 2, zz, "+"), x)))[1:8, 9:16]
  s <- asymds(P, model = "slide", maxit = 5000, tol = 1e-14)
  expect_lt(s$stress, 1e-8)
  expect_equal(sqrt(sum(s$slide^2)), sqrt(sum(zz^2)), tolerance = 1e-4)
  d <- as.matrix(dist(rbind(sweep(s$coords, 2, s$slide, "+"),
                            s$coords)))[1:8, 9:16]
  expect_equal(d, P, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(s$cols, sweep(s$coords, 2, s$slide, "-"), tolerance = 1e-12)
  expect_error(asymds(-P, model = "slide"), "non-negative")
  expect_error(asymds(P[, 1:3]), "square")
})

test_that("addcst() reproduces Borg and Groenen section 19.3", {
  D <- matrix(c(0, pi, pi / 4, pi / 2, pi, 0, 3 * pi / 4, pi / 2,
                pi / 4, 3 * pi / 4, 0, 3 * pi / 4,
                pi / 2, pi / 2, 3 * pi / 4, 0), 4)
  a <- addcst(D)
  expect_equal(round(a$c, 3), 1.291)
  # Cailliez (1983): the largest real eigenvalue of [0, 2B; -I, -4Br]
  n <- 4
  J <- diag(n) - 1 / n
  B <- -0.5 * J %*% D^2 %*% J
  Br <- -0.5 * J %*% D %*% J
  M <- rbind(cbind(matrix(0, n, n), 2 * B), cbind(-diag(n), -4 * Br))
  e <- eigen(M, only.values = TRUE)$values
  cs <- max(Re(e[abs(Im(e)) < 1e-9]))
  expect_equal(a$c, cs, tolerance = 1e-7)
  expect_gt(min(a$ev), -1e-8)
  # the book prints 5.61, 2.22, 0.00 and -1.21; the last is -1.204 to the
  # four decimals of Table 19.1, so the print rounds it up
  expect_equal(round(a$ev0, 2), c(5.61, 2.22, 0, -1.20))
  expect_equal(a$D, (D + a$c) * (1 - diag(n)), tolerance = testthat_tolerance())
  expect_false(a$floor)
  expect_error(addcst(D[1:2, 1:2]), "three rows")
  D2 <- D
  D2[1, 2] <- 1
  expect_error(addcst(D2), "symmetric")
})

test_that("cmdsf()$ev holds every eigenvalue, the negative ones too", {
  D <- matrix(c(0, pi, pi / 4, pi / 2, pi, 0, 3 * pi / 4, pi / 2,
                pi / 4, 3 * pi / 4, 0, 3 * pi / 4,
                pi / 2, pi / 2, 3 * pi / 4, 0), 4)
  f <- cmdsf(D)
  ev <- eigen(-0.5 * (diag(4) - 0.25) %*% D^2 %*% (diag(4) - 0.25),
              symmetric = TRUE)$values
  expect_equal(f$ev, ev, tolerance = 1e-10)
  expect_equal(f$eigen, ev[1:2], tolerance = 1e-10)
  expect_lt(min(f$ev), -1)
})

test_that("addcst(type = \"ma\") reproduces Borg and Groenen section 19.4", {
  # Figure 19.3: a 3 by 3 grid, delta = d - 1 off the diagonal
  X <- cbind(rep(c(1, 0, -1), each = 3), rep(c(1, 0, -1), 3))
  D <- as.matrix(dist(X)) - 1
  diag(D) <- 0
  a <- addcst(D, type = "ma", c0 = 4, maxit = 1)
  # the book prints c1 = 0.997 and c2 = -0.55 after one step
  expect_equal(round(a$roots[2], 3), 0.997)
  expect_equal(round(a$roots[1], 2), -0.55)
  expect_equal(a$c, a$roots[2], tolerance = testthat_tolerance())
  expect_equal(a$cs, c(4, a$c), tolerance = testthat_tolerance())
  expect_equal(a$iter, 1, tolerance = testthat_tolerance())
  # eq. 19.7 written out in plain R
  n <- 9
  J <- diag(n) - 1 / n
  B <- -J %*% D^2 %*% J / 2
  Br <- -J %*% D %*% J / 2
  Q <- eigen(B + 8 * Br + 8 * J, symmetric = TRUE)$vectors[, 1:2]
  qa <- (n - 1 - sum(diag(t(Q) %*% J %*% Q))) / 2
  qb <- 2 * (sum(diag(Br)) - sum(diag(t(Q) %*% Br %*% Q)))
  qd <- sum(diag(B)) - sum(diag(t(Q) %*% B %*% Q))
  rt <- (-qb + c(-1, 1) * sqrt(qb^2 - 4 * qa * qd)) / (2 * qa)
  expect_equal(a$roots, rt, tolerance = 1e-10)
  # iterated to the end it finds the true constant 1
  f <- addcst(D, type = "ma", c0 = 4)
  expect_true(f$conv)
  expect_equal(f$c, 1, tolerance = 1e-8)
  expect_equal(f$D, (D + 1) * (1 - diag(n)), tolerance = 1e-8,
               ignore_attr = TRUE)
  expect_equal(sum(abs(f$ev[3:9])), 0, tolerance = 1e-7)
  # the default start is the triangle-inequality constant, here 1
  g <- addcst(D, type = "ma")
  expect_equal(g$c0, 1, tolerance = testthat_tolerance())
  expect_equal(g$c, 1, tolerance = 1e-8)
  expect_false(g$floor)
  expect_error(addcst(D, type = "ma", ndim = 8), "at most 7")
  expect_error(addcst(D, type = "x"), "`type`")
})
