# The tunnelling method of Groenen and Heiser (1996), Psychometrika
# 61(3), 529-550, doi:10.1007/BF02294553: smxtnl(), smxtau(), smxtun(),
# smxloc(), smxlsm(), smxgrv(). Expected values are computed here from the
# definitions or printed in the paper (Case 1).

dl4 <- function() {
  D <- matrix(1 / sqrt(6), 4, 4)
  diag(D) <- 0
  D
}
lt <- function(D) D[lower.tri(D)]
# the paper's normalised stress sigma(X) / eta_delta^2, unit weights
nst <- function(X, D) sum((lt(D) - lt(as.matrix(dist(X))))^2) / sum(lt(D)^2)

test_that("Case 1: the stationary values of de Leeuw's four objects", {
  D <- dl4()
  d <- 1 / sqrt(6)
  # line: distances 1,1,1,2,2,3 times a; triangle + centroid; square
  sq <- d^2 * (6 - (4 + 2 * sqrt(2))^2 / 8)
  expect_equal(round(sq, 8), 0.02859548)
  expect_equal(round(d^2 * (6 - 100 / 20), 8), 0.16666667)
  X1 <- cbind(c(-3, -1, 1, 3), 0) / 6
  r <- smxtnl(D, X = X1, ntun = 10)
  expect_equal(unname(r$trace[1, "sloc"]), 0.16666667, tolerance = 1e-7)
  expect_equal(r$stress, sq, tolerance = 1e-7)
  expect_equal(r$stress, nst(r$X, D), tolerance = 1e-10)
  h <- sqrt(3) / 2
  X2 <- rbind(c(0, 1), c(-h, -0.5), c(h, -0.5), c(0, 0)) / 2
  r2 <- smxtnl(D, X = X2, ntun = 0)
  expect_equal(r2$stress, 0.06698730, tolerance = 1e-7)
})

test_that("the tunnelling function is the stress-based definition", {
  set.seed(11)
  D <- as.matrix(dist(matrix(runif(14), 7)))
  Xs <- smxtnl(D, ntun = 0)$X
  X <- Xs + matrix(rnorm(14, sd = 0.2), 7)
  X2 <- Xs + matrix(rnorm(14, sd = 0.2), 7)
  cc <- sqrt(length(lt(D)) / sum(lt(D)^2))
  s <- function(Y) {
    sum((cc * lt(D) - lt(as.matrix(dist(cc * Y))))^2) / length(lt(D))
  }
  P <- function(Y, Z) {
    sum((lt(as.matrix(dist(cc * Z))) - lt(as.matrix(dist(cc * Y))))^2)
  }
  lam <- 1 / 3
  om <- 7 / 4
  r <- smxtau(D, X, Xs)
  ref <- abs(s(X) - s(Xs))^lam * (1 + om / P(X, Xs))
  expect_equal(r$tau, ref, tolerance = 1e-10)
  expect_equal(r$s, s(X), tolerance = 1e-12)
  expect_equal(r$P, P(X, Xs), tolerance = 1e-12)
  # two poles: the geometric mean of the pole factors
  r2 <- smxtau(D, X, rbind(Xs, X2), lambda = 0.5, omega = 2)
  ref2 <- abs(s(X) - s(Xs))^0.5 *
    sqrt((1 + 2 / P(X, Xs)) * (1 + 2 / P(X, X2)))
  expect_equal(r2$tau, ref2, tolerance = 1e-10)
  # Table 1 elements
  e <- r$elements
  a <- s(X) - s(Xs)
  q <- P(X, Xs)
  expect_equal(unname(e), c(a, abs(a), abs(a) / q, q, abs(a)^lam / q,
                            abs(a)^lam * (1 + 1 / q),
                            abs(a)^lam * (1 + om / q), ref),
               tolerance = 1e-10)
  # rotation invariance (Table 1, row 4) and the pole at X*
  th <- 0.7
  R <- matrix(c(cos(th), sin(th), -sin(th), cos(th)), 2)
  expect_equal(smxtau(D, X %*% R, Xs)$tau, r$tau, tolerance = 1e-10)
  expect_true(is.na(smxtau(D, Xs %*% R, Xs)$tau))
})

test_that("the majorizer of eq. 25 lies above e F(q, X) and touches at Y", {
  for (k in 1:5) {
    set.seed(20 + k)
    n <- 6 + k
    D <- as.matrix(dist(matrix(runif(2 * n), n)))
    D <- D * exp(matrix(rnorm(n * n, sd = 0.2), n))
    D <- (D + t(D)) / 2
    q <- if (k %% 2 == 0) 1.5 else 2
    Xs <- smxtnl(D, p = q, ntun = 0)$X
    Y <- Xs + matrix(rnorm(2 * n, sd = 0.3), n)
    X <- Xs + matrix(rnorm(2 * n, sd = 0.3), n)
    r <- smxtau(D, X, Xs, Y, p = q, lambda = 1 / (k + 1), omega = k)
    expect_gt(r$s, r$sstar)
    expect_lte(r$ef, r$dq + 1e-10)
    r0 <- smxtau(D, Y, Xs, Y, p = q, lambda = 1 / (k + 1), omega = k)
    expect_equal(r0$ef, 0, tolerance = 1e-12)
    expect_equal(r0$dq, 0, tolerance = 1e-12)
    # the update lowers the tunnelling function
    expect_lte(r$taun, r$tauy * (1 + 1e-12))
  }
})

test_that("tunnelling never ends above the local minimum it left", {
  set.seed(31)
  D <- as.matrix(dist(matrix(runif(20), 10)))
  D <- D * exp(matrix(rnorm(100, sd = 0.3), 10))
  D <- (D + t(D)) / 2
  for (q in c(1, 2)) {
    r <- smxtnl(D, ndim = 1 + (q == 1), p = q, ntun = 5, tmax = 300)
    tr <- r$trace
    ok <- tr[, "ok"] == 1 & tr[, "step"] > 0
    sl <- tr[, "sloc"]
    sl[is.na(sl)] <- Inf
    prev <- cummin(sl[c(1, seq_len(nrow(tr) - 1))])
    expect_true(all(tr[ok, "stun"] <= prev[ok] + 1e-12))
    expect_true(all(tr[ok, "sloc"] <= tr[ok, "stun"] + 1e-10))
    expect_lte(r$stress, tr[1, "sloc"] + 1e-12)
    # the result is the lowest minimum, iterated on until its stress no
    # longer falls: at most the lowest stress the trace records, and within the
    # reach of the stopping rule (1.6e-6 relative here)
    m <- min(tr[, "sloc"], na.rm = TRUE)
    expect_lte(r$stress, m + 1e-12)
    expect_equal(r$stress, m, tolerance = 1e-5)
  }
})

test_that("equal seeds give equal results", {
  set.seed(41)
  D <- as.matrix(dist(matrix(runif(16), 8)))
  a <- smxtnl(D, ndim = 1, ntun = 3, seed = 7)
  b <- smxtnl(D, ndim = 1, ntun = 3, seed = 7)
  expect_identical(a$X, b$X)
  expect_identical(a$trace, b$trace)
  expect_identical(smxloc(D, nstart = 5, seed = 3)$stress,
                   smxloc(D, nstart = 5, seed = 3)$stress)
})

test_that("the slice holds the stress on the line and a touching majorizer", {
  D <- dl4()
  r <- smxtnl(D, X = cbind(c(-3, -1, 1, 3), 0) / 6, ntun = 1)
  s <- r$slice
  xo <- if (is.null(r$xo)) r$y0 else r$xo
  for (i in c(1, 100, 241)) {
    Xt <- r$x1 + s[i, "t"] * (xo - r$x1)
    expect_equal(unname(s[i, "s"]), nst(Xt, D), tolerance = 1e-10)
  }
  i0 <- which.min(abs(s[, "t"] - r$tsup[1]))
  expect_equal(unname(s[i0, "mu0"]), unname(s[i0, "s"]), tolerance = 1e-10)
  expect_true(all(s[, "mu0"] >= s[, "s"] - 1e-10))
  expect_true(all(s[, "mu1"] >= s[, "s"] - 1e-10))
})

test_that("smxloc counts minima by congruence and anchors as Figure 5", {
  set.seed(51)
  X <- matrix(runif(12), 6)
  D <- as.matrix(dist(X))
  r <- smxloc(D, nstart = 10, anchor = c(2, 4, 5))
  expect_equal(sum(r$count), 10, tolerance = testthat_tolerance())
  expect_length(r$stress, 10)
  expect_equal(r$mstress[1], min(r$stress), tolerance = testthat_tolerance())
  expect_lt(r$mstress[1], 1e-8)
  expect_equal(r$pct, 100 * r$count / 10, tolerance = testthat_tolerance())
  expect_true(all(diff(r$mstress) > 0))
  B <- r$conf[1:6, ]
  expect_equal(unname(B[2, ]), c(0, 0), tolerance = 1e-12)
  expect_equal(unname(B[4, 2]), 0, tolerance = 1e-12)
  expect_gt(B[4, 1], 0)
  expect_gt(B[5, 2], 0)
  # the best minimum is the configuration up to rotation and reflection
  expect_equal(lt(as.matrix(dist(B))), lt(D), tolerance = 1e-5)
})

test_that("smxlsm runs the design of Tables 2 and 3", {
  s <- smxlsm(n = c(5, 6), ndim = 1:2, err = c(0, 50), nstart = 8)
  expect_equal(nrow(s$cells), 8, tolerance = testthat_tolerance())
  expect_equal(s$cells$ndim, rep(1:2, each = 4),
      tolerance = testthat_tolerance())
  expect_true(all(s$cells$nmin >= 1 & s$cells$nbest >= 1))
  expect_true(all(s$cells$nbest <= 8))
  # error-free gauges: SMACOF reaches stress 0 in two dimensions
  z <- s$cells$err == 0 & s$cells$ndim == 2
  expect_true(all(s$cells$best[z] < 1e-8))
  expect_output(print(s), "0%")
  expect_equal(smxlsm(n = 5, ndim = 2, p = 1, nstart = 3)$p, 1,
      tolerance = testthat_tolerance())
})

test_that("smxgrv is the gravity model of eqs. 29-30", {
  N <- matrix(c(0, 4, 0, 2,
                6, 9, 1, 3,
                0, 1, 0, 5,
                2, 1, 7, 0), 4, byrow = TRUE)
  g <- smxgrv(N)
  S <- (N + t(N)) / 2
  diag(S) <- 0
  m <- rowSums(S)
  expect_equal(unname(g$m), m, tolerance = testthat_tolerance())
  expect_equal(g$D[1, 2], sqrt(m[1] * m[2] / S[1, 2]),
      tolerance = testthat_tolerance())
  expect_equal(g$D[3, 4], sqrt(m[3] * m[4] / S[3, 4]),
      tolerance = testthat_tolerance())
  expect_true(is.na(g$D[1, 3]))
  expect_equal(g$w[1, 3], 0, tolerance = testthat_tolerance())
  expect_equal(sum(g$w), 2 * sum(S[lower.tri(S)] > 0),
      tolerance = testthat_tolerance())
  expect_error(smxgrv(matrix(-1, 2, 2)), "non-negative")
})

test_that("smxtun reports the iterations of each cell", {
  g <- as.matrix(expand.grid(1:3, 1:3))
  D <- as.matrix(dist(g))
  set.seed(61)
  X0 <- matrix(rnorm(18), 9)
  r <- smxtun(D, X = X0, lambda = 1 / c(2, 3), omega = c(1, 2), tmax = 100)
  expect_equal(dim(r$z), c(2L, 2L), tolerance = testthat_tolerance())
  expect_equal(r$x, c(2, 3), tolerance = testthat_tolerance())
  expect_equal(r$y, c(1, 2), tolerance = testthat_tolerance())
  expect_true(all(r$z <= 100))
  expect_true(all(r$send[r$ok == 1] <= r$sstar + 1e-12))
  r2 <- smxtun(D, X = X0, lambda = 1 / c(2, 3), omega = c(1, 2), tmax = 100)
  expect_identical(r$z, r2$z)
})

test_that("tunnelling in smxcmp is never above SMACOF from the same start", {
  set.seed(71)
  D <- as.matrix(dist(matrix(runif(16), 8)))
  D <- (D * exp(matrix(rnorm(64, sd = 0.3), 8)))
  D <- (D + t(D)) / 2
  r <- smxcmp(D, ndim = 1, p = 1, nstart = 4, methods = c("smacof", "tunnel"),
              ntun = 3)
  expect_true(all(r$stress[, 2] <= r$stress[, 1] + 1e-6))
})

test_that("refusals", {
  D <- dl4()
  expect_error(smxtnl(D, p = 3), "from 1 to 2")
  expect_error(smxcmp(D, p = 3, methods = "tunnel", nstart = 1),
               "1 <= `p` <= 2", fixed = TRUE)
  X1 <- cbind(c(-3, -1, 1, 3), 0) / 6
  Xs <- smxtnl(D, X = X1, ntun = 0)$X
  expect_error(smxtau(D, X1, Xs, Y = Xs), "higher stress")
  expect_error(smxloc(D, anchor = 9), "anchor")
  expect_error(smxtun(D, X = X1, lambda = 2, omega = 1), "lambda")
})
