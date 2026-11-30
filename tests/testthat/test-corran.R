# corran(), webip() and vecunf() against printed results and plain R.

crime <- function() {
  # Borg and Groenen (2005), Table 24.5 (U.S. Statistical Abstract 1970)
  matrix(c(12.2, 26.1, 71.8, 168, 790, 2183, 551,
           11.7, 18.5, 50.3, 215, 763, 1125, 223,
           10.1, 17.1, 45.6, 150, 885, 1211, 109,
           3.6, 11.8, 63.3, 43, 1456, 3106, 581,
           9.6, 20.4, 251.1, 187, 765, 2028, 518,
           3.5, 12, 99.5, 88, 1134, 1531, 878,
           3, 9.3, 57.3, 115, 505, 1572, 292,
           7.9, 15.5, 443.3, 209, 1414, 2025, 682,
           8.8, 15.5, 82, 169, 807, 1025, 289,
           5.7, 12.3, 22, 73, 646, 2049, 165), 7,
         dimnames = list(c("murder", "rape", "robbery", "assault",
                           "burglary", "larceny", "auto"),
                         c("AK", "AL", "AR", "HI", "IL", "MA", "NE", "NY",
                           "TN", "WY")))
}

test_that("corran() reproduces Borg and Groenen Tables 24.6 and 24.7", {
  ca <- corran(crime())
  expect_equal(round(ca$sv, 3), c(0.195, 0.143, 0.123, 0.086, 0.014, 0.002))
  expect_equal(round(100 * cumsum(ca$share), 1)[1:4],
               c(46.8, 72.0, 90.6, 99.7))
  expect_equal(round(ca$total, 3), 0.081)
  expect_equal(unname(round(ca$rmass, 3)),
               c(0.002, 0.005, 0.035, 0.041, 0.268, 0.523, 0.126))
  sg <- sign(ca$rowp["robbery", 1:2])
  expect_equal(unname(round(sg[1] * ca$rowp[, 1], 3)),
               c(0.012, -0.015, 0.656, 0.157, 0.077, -0.156, 0.249))
  expect_equal(unname(round(-sg[2] * ca$rowp[, 2], 3)),
               c(-0.470, -0.258, -0.055, -0.421, -0.101, 0.029, 0.268))
  expect_equal(unname(round(sg[1] * ca$cols[, 1], 3)),
               c(-0.469, 0.068, -0.427, -0.886, 0.464, 1.035, -0.794, 1.578,
                 0.606, -1.784))
  expect_equal(unname(round(ca$rctr[, 1], 3)),
               c(0, 0, 0.393, 0.027, 0.042, 0.333, 0.205))
  expect_equal(unname(round(ca$rin, 3)),
               c(0.001, 0.001, 0.023, 0.012, 0.011, 0.015, 0.019))
  expect_equal(unname(round(rowSums(ca$rcor[, 1:2]), 3)),
               c(0.642, 0.421, 0.653, 0.708, 0.403, 0.876, 0.879))
  expect_equal(unname(round(rowSums(ca$ccor[, 1:2]), 3)),
               c(0.483, 0.742, 0.836, 0.713, 0.192, 0.663, 0.632, 0.793,
                 0.752, 0.930))
})

test_that("corran() is the SVD of the standardised residuals", {
  tb <- crime()
  P <- tb / sum(tb)
  r <- rowSums(P)
  cc <- colSums(P)
  S <- (P - outer(r, cc)) / sqrt(outer(r, cc))
  s <- svd(S)
  ca <- corran(tb)
  expect_equal(ca$sv, s$d[1:6], tolerance = 1e-10)
  expect_equal(abs(ca$rowp), abs(sweep(s$u[, 1:6] / sqrt(r), 2, s$d[1:6],
                                       "*")), tolerance = 1e-8,
               ignore_attr = TRUE)
  expect_equal(ca$chisq, unname(suppressWarnings(
    stats::chisq.test(tb)$statistic)), tolerance = 1e-10)
  expect_equal(ca$df, 54, tolerance = testthat_tolerance())
  expect_equal(colSums(ca$rctr), rep(1, 6), tolerance = 1e-10)
  expect_equal(colSums(ca$cctr), rep(1, 6), tolerance = 1e-10)
  expect_equal(sum(ca$rin), ca$total, tolerance = 1e-12)
  expect_equal(sum(ca$cin), ca$total, tolerance = 1e-12)
  # barycentric: rows principal = row profiles times column standard
  expect_equal(ca$rowp, (tb / rowSums(tb)) %*% ca$cols, tolerance = 1e-10,
               ignore_attr = TRUE)
  # corresp(nf = 2) of MASS, stored in ref/corran.txt by dev/ref/corran.R
  m <- refget("corran")
  expect_equal(sum(tb), m$inp, tolerance = 1e-12, info = "inputs changed")
  expect_equal(m$cor, ca$sv[1:2], tolerance = 1e-10)
})

test_that("corran() keeps equal profiles together and refuses zeros", {
  tb <- matrix(c(8, 39, 25, 3, 13, 9, 30, 11, 2, 10, 7, 6, 39, 1, 2), 5)
  ca <- corran(tb)
  expect_equal(ca$rowp[2, ], ca$rowp[5, ], tolerance = 1e-12)
  F0 <- tb
  F0[3, ] <- 0
  expect_error(corran(F0), "row 3 is all zero")
  expect_error(corran(-tb), "non-negative")
})

test_that("webip() weights reproduce standardised Euclidean distances", {
  set.seed(9)
  X <- matrix(rnorm(60, sd = rep(c(1, 3, 10), each = 20)), 20)
  D <- as.matrix(dist(scale(X)))
  b <- webip(X, D)
  expect_equal(b$w, 1 / apply(X, 2, sd), tolerance = 1e-6)
  expect_lt(b$stress, 1e-10)
  expect_equal(b$tucker, 1, tolerance = 1e-9)
  expect_equal(b$dw, D, tolerance = 1e-5, ignore_attr = TRUE)
})

test_that("webip() of chi-square distances is correspondence analysis", {
  tb <- t(crime())
  rp <- tb / rowSums(tb)
  cm <- colSums(tb) / sum(tb)
  D <- as.matrix(dist(sweep(rp, 2, sqrt(cm), "/")))
  b <- webip(rp, D, mass = rowSums(tb), maxit = 1e5, tol = 1e-15)
  expect_equal(b$w, 1 / sqrt(cm), tolerance = 1e-6, ignore_attr = TRUE)
  ca <- corran(tb)
  expect_equal(abs(b$rowp[, 1:2]), abs(ca$rowp[, 1:2]), tolerance = 1e-5,
               ignore_attr = TRUE)
  expect_equal(b$sv[1:6], ca$sv, tolerance = 1e-5)
})

test_that("webip() decomposes the dissimilarities at its optimum", {
  set.seed(10)
  P <- prop.table(matrix(rpois(80, 20), 16), 1)
  D <- acos(pmin(sqrt(P) %*% t(sqrt(P)), 1))
  b <- webip(P, D, tol = 1e-14, maxit = 5000)
  r <- rep(1 / 16, 16)
  u <- upper.tri(D)
  rr <- outer(r, r)[u]
  dw <- as.matrix(dist(sweep(P, 2, b$w, "*")))[u]
  expect_equal(b$stress, sum(rr * (D[u] - dw)^2) / sum(rr * D[u]^2),
               tolerance = 1e-10)
  # eta_delta^2 = eta^2(w*) + sigma^2 (Greenacre and Groenen 2016, sec. 4)
  expect_equal(sum(rr * D[u]^2), sum(b$inertia) +
                 sum(rr * (D[u] - dw)^2), tolerance = 1e-6)
  expect_equal(sum(b$inertia), sum(rr * dw^2), tolerance = 1e-10)
  expect_equal(colSums(b$rctr), rep(1, length(b$sv)), tolerance = 1e-10)
  expect_equal(rowSums(b$ccor), rep(1, 5), tolerance = 1e-10,
               ignore_attr = TRUE)
  expect_error(webip(cbind(P, 1), D), "column 6 is constant")
  expect_error(webip(P, D[1:3, 1:3]), "16 by 16")
})

test_that("vecunf() is the Eckart-Young fit of X Y'", {
  set.seed(12)
  P <- matrix(rnorm(48), 8)
  v <- vecunf(P)
  s <- svd(P)
  H <- s$u[, 1:2] %*% diag(s$d[1:2]) %*% t(s$v[, 1:2])
  expect_equal(v$coords %*% t(v$vectors), H, tolerance = 1e-10)
  expect_equal(v$fit, sum(s$d[1:2]^2) / sum(s$d^2), tolerance = 1e-12)
  expect_equal(crossprod(v$vectors), diag(2), tolerance = 1e-10)
  vc <- vecunf(P, ctr = TRUE)
  expect_equal(vc$sv, svd(scale(P, scale = FALSE))$d, tolerance = 1e-10)
  e <- vecunf(P, xs = v$coords[, 1, drop = FALSE])
  expect_equal(e$vectors, t(coef(lm(P ~ v$coords[, 1] - 1))),
               tolerance = 1e-10, ignore_attr = TRUE)
  expect_error(vecunf(P, ndim = 7), "at most 6")
  expect_error(vecunf(P, xs = matrix(1, 3, 1)), "8 rows")
})

test_that("vecunf(unit = TRUE) fits unit vectors (eq. 16.2)", {
  set.seed(12)
  P <- matrix(rnorm(48), 8)
  # the best unit y for fixed X, by a search over the angle (2-D)
  ang <- function(X, p) {
    f <- function(t) sum((X %*% c(cos(t), sin(t)) - p)^2)
    g <- seq(0, 2 * pi, length.out = 721)
    t0 <- g[which.min(vapply(g, f, 0))]
    t1 <- optimize(f, t0 + c(-0.01, 0.01), tol = 1e-12)$minimum
    c(cos(t1), sin(t1))
  }
  u <- vecunf(P, unit = TRUE)
  expect_true(u$conv)
  expect_equal(rowSums(u$vectors^2), rep(1, 6), tolerance = 1e-12)
  for (j in 1:6) {
    expect_equal(u$vectors[j, ], ang(u$coords, P[, j]), tolerance = 1e-6)
  }
  Y <- u$vectors
  expect_equal(u$coords, P %*% Y %*% solve(crossprod(Y)), tolerance = 1e-4)
  expect_equal(u$rss, sum((u$coords %*% t(Y) - P)^2), tolerance = 1e-10)
  # rss0: the SVD fit with the rows of Y scaled to length 1 (Mdpref)
  s <- svd(P)
  Y0 <- s$v[, 1:2] / sqrt(rowSums(s$v[, 1:2]^2))
  r0 <- sum((s$u[, 1:2] %*% diag(s$d[1:2]) %*% t(Y0) - P)^2)
  expect_equal(u$rss0, r0, tolerance = 1e-10)
  expect_lt(u$rss, u$rss0)
  expect_equal(u$fit, 1 - u$rss / sum(P^2), tolerance = 1e-12)
  # external, one dimension: y_j = sign(x'p_j)
  x <- matrix(1:8 - 4.5, 8)
  e <- vecunf(P, xs = x, unit = TRUE)
  expect_equal(c(e$vectors), sign(c(crossprod(x, P))),
      tolerance = testthat_tolerance())
  expect_equal(e$rss0, vecunf(P, xs = x)$rss, tolerance = 1e-12)
  # external, two dimensions
  X2 <- cbind(x, (1:8)^2 / 10)
  e2 <- vecunf(P, xs = X2, unit = TRUE)
  for (j in 1:6) {
    expect_equal(e2$vectors[j, ], ang(X2, P[, j]), tolerance = 1e-6)
  }
  expect_null(vecunf(P)$rss0)
})

test_that("webip() rows in all dimensions keep the fitted distances", {
  # D_w = diag(w^2): the row principal coordinates reproduce d_ij(w); the
  # printed shares of Greenacre and Groenen (2016, Figure 2) come from
  # D_w = diag(w) instead (see the help page)
  set.seed(5)
  X <- matrix(runif(40), 10)
  D <- as.matrix(dist(X %*% diag(c(1, 2, 0.5, 3)))) + 0.05 * (1 - diag(10))
  b <- webip(X, D, tol = 1e-13, maxit = 5000)
  expect_equal(unname(as.matrix(dist(b$rowp))), unname(b$dw),
               tolerance = 1e-8)
  Y <- sweep(X, 2, colMeans(X))
  a2 <- svd(Y %*% diag(b$w))$d^2
  expect_equal(b$share, a2 / sum(a2), tolerance = 1e-8)
  a1 <- svd(Y %*% diag(sqrt(b$w)))$d^2
  expect_gt(max(abs(b$share - a1 / sum(a1))), 1e-3)
})
