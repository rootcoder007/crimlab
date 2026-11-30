# ewacc(): the identical-witness case has the closed form
# theta = (choice rate - a) / b; otherwise the log-likelihood of eq. 21.35
# is maximised independently by optimize() and the information and the
# likelihood-ratio interval are checked by finite differences and a grid.

test_that("ewacc closed form for identical witnesses", {
  r <- ewacc(rep(c(TRUE, FALSE), 50), 0.6, 0.1, 0.7)
  expect_equal(r[["theta"]], 0.5, tolerance = 1e-12)
  expect_equal(r[["acc"]], rep(0.65, 100), tolerance = 1e-12)
  # Fisher information n b^2 / (p (1 - p)) at p = 0.5, b = 0.4
  expect_equal(r[["se"]], 1 / sqrt(100 * 0.16 / 0.25), tolerance = 1e-10)
  expect_identical(r[["n"]], 100L)
  r <- ewacc(c(1, 0, 0, 1, 0), 0.6, 0.1, 0.7)
  expect_equal(r[["theta"]], (0.4 - 0.3) / 0.4, tolerance = 1e-12)
  # a choice rate above p(1) = 0.7: the maximum is at 1
  expect_identical(ewacc(c(1, 1, 1, 0), 0.6, 0.1, 0.7)[["theta"]], 1)
})

ewll <- function(t, x, p1, p2, a1) {
  p <- (1 - a1) + (p1 + p2 + a1 - 1) * t
  sum(x * log(p) + (1 - x) * log(1 - p))
}

test_that("ewacc maximises eq. 21.35 with witness-level probabilities", {
  set.seed(3)
  n <- 40
  p1 <- runif(n, 0.4, 0.8)
  p2 <- runif(n, 0, 0.15)
  a1 <- runif(n, 0.5, 0.9)
  x <- rbinom(n, 1, 0.45)
  r <- ewacc(x, p1, p2, a1, level = 0.9)
  o <- optimize(ewll, c(0, 1), x = x, p1 = p1, p2 = p2, a1 = a1,
                maximum = TRUE, tol = 1e-12)
  expect_equal(r[["theta"]], o$maximum, tolerance = 1e-7)
  expect_equal(r[["loglik"]], ewll(o$maximum, x, p1, p2, a1),
               tolerance = 1e-12)
  expect_equal(r[["acc"]], p1 * r[["theta"]] + a1 * (1 - r[["theta"]]),
               tolerance = 1e-12)
  h <- 1e-4
  t <- r[["theta"]]
  d2 <- (ewll(t + h, x, p1, p2, a1) - 2 * ewll(t, x, p1, p2, a1) +
           ewll(t - h, x, p1, p2, a1)) / h^2
  expect_equal(r[["se"]], 1 / sqrt(-d2), tolerance = 1e-6)
  dv <- function(t) {
    2 * (o$objective - ewll(t, x, p1, p2, a1)) - qchisq(0.9, 1)
  }
  ends <- c(uniroot(dv, c(0, o$maximum), tol = 1e-13)$root,
            uniroot(dv, c(o$maximum, 1), tol = 1e-13)$root)
  expect_equal(unname(r[["ci"]]), ends, tolerance = 1e-9)
})

test_that("ewacc at the boundary and row order", {
  r <- ewacc(rep(0, 10), 0.6, 0.1, 0.7)
  expect_identical(r[["theta"]], 0)
  expect_true(is.na(r[["se"]]))
  expect_identical(r[["ci"]][["lo"]], 0)
  # upper end: 2 * (l(0) - l(t)) = qchisq(.95, 1) with p(t) = .3 + .4 t
  f <- function(t) {
    2 * 10 * (log(0.7) - log(0.7 - 0.4 * t)) - qchisq(0.95, 1)
  }
  u <- uniroot(f, c(0, 1), tol = 1e-13)$root
  expect_equal(r[["ci"]][["hi"]], u, tolerance = 1e-9)
  expect_identical(ewacc(rep(1, 5), 0.9, 0.1, 0.2)[["theta"]], 1)
  set.seed(4)
  x <- rbinom(20, 1, 0.5)
  p1 <- runif(20, 0.3, 0.7)
  k <- sample(20)
  expect_equal(ewacc(x[k], p1[k], 0.1, 0.6)[["theta"]],
               ewacc(x, p1, 0.1, 0.6)[["theta"]], tolerance = 1e-13)
})

test_that("ewacc missing values and refusals", {
  r <- ewacc(c(1, NA, 0, 1), 0.6, 0.1, 0.7, narm = TRUE)
  expect_equal(r[["theta"]], ewacc(c(1, 0, 1), 0.6, 0.1, 0.7)[["theta"]],
      tolerance = testthat_tolerance())
  e <- function(m, ...) expect_error(ewacc(...), m, fixed = TRUE)
  e("ewacc: missing values: give `narm = TRUE` to drop those witnesses.",
    c(1, NA), 0.6, 0.1, 0.7)
  e("ewacc: `p1 + p2` must be at most 1.", 1, 0.9, 0.2, 0.7)
  e("ewacc: `p1` must be between 0 and 1.", 1, 1.2, 0, 0.7)
  e("ewacc: `a1` must be numbers, one or one per witness (2).", c(1, 0),
    0.6, 0.1, c(0.7, 0.7, 0.7))
  e("ewacc: every witness has p1 + p2 + a1 = 1: theta is not identified.",
    c(1, 0), 0.5, 0.2, 0.3)
  e("ewacc: `x` must be 1 or 0, TRUE or FALSE.", 2, 0.6, 0.1, 0.7)
  e("ewacc: `level` must be one number strictly between 0 and 1.", 1, 0.6,
    0.1, 0.7, level = 1)
  e("ewacc: a witness made a choice of probability 0 for every theta.",
    c(1, 0), c(0, 0.6), 0, c(1, 0.7))
})
