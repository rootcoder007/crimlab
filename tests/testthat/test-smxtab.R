# smxcmp(), smxsim(): tunnelling, the classical start, missing data and the
# tables of Groenen, Heiser and Meulman (1999), Tables 2, 4, 5, 6.

s1 <- function(X, D, w = 1 - diag(nrow(D))) {
  d <- as.matrix(dist(X))
  i <- lower.tri(D) & w > 0
  a <- sum(w[i] * D[i] * d[i])
  sqrt(1 - a^2 / (sum(w[i] * d[i]^2) * sum(w[i] * D[i]^2)))
}

test_that("tunnel: never above SMACOF from the same start", {
  D <- as.matrix(dist(c(0, 1, 3, 4, 7, 9)))
  r <- smxcmp(D, ndim = 1, nstart = 12, methods = c("smacof", "tunnel"),
              seed = 4)
  # stress-1 is a square root: a zero stress comes out at about
  # the square root of the machine epsilon, 1.5e-8
  expect_true(all(r$stress[, 2] <= r$stress[, 1] + 1e-7))
  # unidimensional, error-free: the global minimum is stress 0; the
  # published method (a failed step after tmax iterations ends the search)
  # reaches it from more starts than SMACOF, not from every start
  expect_true(any(r$stress[, 1] > 1e-3))
  expect_gt(sum(r$stress[, 2] < 1e-4), sum(r$stress[, 1] < 1e-4))
})

test_that("tunnel: finds the zero-stress solution in two dimensions", {
  set.seed(3)
  D <- as.matrix(dist(matrix(runif(16), 8)))
  r <- smxcmp(D, nstart = 6, methods = c("smacof", "tunnel"), seed = 9)
  expect_true(all(r$stress[, 2] <= r$stress[, 1] + 1e-7))
  # SMACOF stops at a relative change of 1e-8 in sigma / eta_delta^2, so a
  # zero-stress solution has stress-1 near sqrt(1e-8) = 1e-4; the local
  # minima of the other starts are near 0.0127
  expect_lt(r$min[2], 1e-3)
  expect_error(smxcmp(D, p = 3, methods = "tunnel"), "<= 2")
})

test_that("ptab, qtab and nstart per method (Tables 5, 6)", {
  set.seed(2)
  D <- as.matrix(dist(matrix(runif(20), 10)))
  a <- smxcmp(D, p = c(1, 1.5, 2), nstart = 4, smooth = 3,
              methods = c("smooth", "smacof"))
  for (k in 1:3) {
    b <- smxcmp(D, p = a$p[k], nstart = 4, smooth = 3,
                methods = c("smooth", "smacof"))
    expect_equal(unname(a$ptab[k, ]), b$min, tolerance = testthat_tolerance())
  }
  expect_equal(a$stress, smxcmp(D, p = 1, nstart = 4, smooth = 3,
                                methods = c("smooth", "smacof"))$stress,
                                    tolerance = testthat_tolerance())
  q <- a$qtab
  v <- a$stress[, 2]
  expect_equal(unname(q[1:7, 2]),
               unname(quantile(v, c(1, 0.9, 0.75, 0.5, 0.25, 0.1, 0))),
                   tolerance = testthat_tolerance())
  expect_equal(unname(q[8:9, 2]), c(mean(v), sd(v)),
      tolerance = testthat_tolerance())
  n <- smxcmp(D, nstart = c(2, 5), smooth = 3,
              methods = c("smooth", "smacof"))
  expect_equal(dim(n$stress), c(5L, 2L), tolerance = testthat_tolerance())
  expect_true(all(is.na(n$stress[3:5, 1])))
  expect_equal(n$stress[1:2, 2], smxcmp(D, nstart = 2, smooth = 3,
                                        methods = c("smooth", "smacof"))
               $stress[, 2], tolerance = testthat_tolerance())
})

test_that("missing dissimilarities: weighted stress, kyst refused", {
  set.seed(5)
  X <- matrix(rnorm(24), 12)
  D <- as.matrix(dist(X))
  D[1, 2] <- D[2, 1] <- NA
  D[3, 7] <- D[7, 3] <- NA
  r <- smxcmp(D, nstart = 3, smooth = 3, methods = c("smooth", "smacof"))
  expect_true(all(r$stress < 1e-3))
  expect_error(smxcmp(D, nstart = 2, methods = "kyst"), "complete")
  w <- 1 - diag(12)
  w[1, 2] <- w[2, 1] <- 0
  expect_equal(smxcmp(D, nstart = 2, smooth = 3, methods = "smacof")$stress,
               smxcmp(D, w = w, nstart = 2, smooth = 3,
                      methods = "smacof")$stress,
                          tolerance = testthat_tolerance())
})

test_that("classical start: one run, deterministic (Table 4)", {
  set.seed(8)
  D <- as.matrix(dist(matrix(rnorm(20), 10))) + 0.1 * (1 - diag(10))
  a <- smxcmp(D, init = "classical", smooth = 3, seed = 1)
  b <- smxcmp(D, init = "classical", smooth = 3, seed = 99)
  expect_equal(nrow(a$stress), 1L, tolerance = testthat_tolerance())
  expect_equal(a$stress, b$stress, tolerance = testthat_tolerance())
  # SMACOF from the classical start converges below the start's stress
  X0 <- cmdscale(D, 2)
  expect_lte(a$stress[1, "smacof" == a$methods], s1(X0, D) + 1e-10)
})

test_that("smxsim aov: Table 2's terms equal a linear model's anova", {
  s <- smxsim(n = c(6, 8), ndim = 1:2, p = c(1, 2), err = c(0.15, 0.3),
              nstart = 3, smooth = 3, methods = c("smooth", "smacof"))
  a <- s$aov
  expect_identical(a$source, c("n", "err", "method", "p", "ndim", "method:p",
                           "ndim:p", "(Model)", "Residual", "(Total)"))
  ce <- s$cells[s$starts$cell, ]
  dd <- data.frame(y = s$starts$stress, n = factor(ce$n),
                   err = factor(ce$err), method = factor(ce$method),
                   p = factor(ce$p), ndim = factor(ce$ndim))
  m <- anova(lm(y ~ n + err + method + p + ndim + method:p + ndim:p, dd))
  expect_equal(a$ss[1:7], unname(m$`Sum Sq`[1:7]), tolerance = 1e-10)
  expect_equal(a$df[1:7], rep(1L, 7), tolerance = testthat_tolerance())
  expect_equal(a$ss[9], m$`Sum Sq`[8], tolerance = 1e-10)
  expect_equal(a$df[9], nrow(dd) - 1L - 7L, tolerance = testthat_tolerance())
  expect_equal(a$F[1:7], unname(m$`F value`[1:7]), tolerance = 1e-8)
  expect_equal(a$ss[8] + a$ss[9], a$ss[10], tolerance = 1e-12)
  expect_output(print(s, table = "aov"), "Residual")
})

test_that("smxsim aov: their design gives their degrees of freedom", {
  # 2 n x 2 e x 3 methods x 3 q x 2 p, one start: their df pattern at 72
  s <- smxsim(n = c(5, 6), ndim = 2:3, p = c(1, 2, Inf), err = c(0.15, 0.3),
              smooth = 2, maxit = 50, init = "classical")
  expect_equal(s$aov$df, c(1L, 1L, 2L, 2L, 1L, 4L, 2L, 13L, 58L, 71L),
      tolerance = testthat_tolerance())
})

test_that("smxsim wide: the cells in the paper's layout (Tables 1, 3, 4)", {
  s <- smxsim(n = 6, ndim = 2, p = c(1, 2), err = c(0.15, 0.3), nstart = 3,
              smooth = 3, methods = c("smooth", "smacof"))
  w <- s$wide
  expect_equal(dim(w$min), c(2L, 4L), tolerance = testthat_tolerance())
  expect_equal(w$err, c(0.15, 0.3))
  expect_equal(w$method, rep(c("smooth", "smacof"), 2),
      tolerance = testthat_tolerance())
  for (r in 1:2) for (k in 1:4) {
    i <- s$cells$err == w$err[r] & s$cells$p == w$p[k] &
      s$cells$method == w$method[k]
    expect_equal(w$min[r, k], s$cells$min[i], tolerance = testthat_tolerance())
    expect_equal(w$mean[r, k], s$cells$mean[i],
        tolerance = testthat_tolerance())
    expect_equal(w$sd[r, k], s$cells$sd[i], tolerance = testthat_tolerance())
  }
  expect_output(print(s, table = "min"), "q=2 smacof")
  expect_output(print(s), "sd")
})

test_that("classical start at q = 2: the methods agree (their Table 4)", {
  s <- smxsim(n = c(10, 20), ndim = 2, p = 2, err = c(0.15, 0.3), smooth = 10,
              init = "classical", methods = c("smooth", "smacof", "kyst"))
  m <- s$wide$min
  # "almost always the same Stress": most cells agree to 1e-3
  expect_gte(mean(abs(c(m[, 1] - m[, 2], m[, 2] - m[, 3])) < 1e-3), 0.5)
  expect_lt(max(abs(m[, 1] - m[, 2])), 0.02)
})
