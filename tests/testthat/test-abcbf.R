# abcbf(): counts checked with deterministic simulators, and convergence to
# a Bayes factor known in closed form (normal location models).

test_that("abcbf counts follow eq. 13.13", {
  s0 <- function(n) seq_len(n) / n
  s1 <- function(n) seq_len(n) / n - 0.1
  r <- abcbf(0, s0, s1, n = 1000, tol = 0.3, prior = c(1, 3), seed = 4)
  n0 <- r$n[["h0"]]
  n1 <- r$n[["h1"]]
  expect_equal(n0 + n1, 1000, tolerance = testthat_tolerance())
  a0 <- sum(seq_len(n0) / n0 <= 0.3)
  a1 <- sum(abs(seq_len(n1) / n1 - 0.1) <= 0.3)
  expect_equal(r$acc, c(h0 = a0, h1 = a1), tolerance = testthat_tolerance())
  expect_equal(r$bf, a0 / a1 * 0.75 / 0.25, tolerance = 1e-14)
  expect_equal(r$rr, (a0 / n0) / (a1 / n1), tolerance = 1e-14)
  expect_identical(r$tol, 0.3)
  # binomial share: about 1/4 of the draws under H0
  expect_lt(abs(n0 - 250), 4 * sqrt(1000 * 0.25 * 0.75))
})

test_that("abcbf approaches the exact Bayes factor", {
  s0 <- function(n) rnorm(n, 1)
  s1 <- function(n) rnorm(n, 0)
  r <- abcbf(0.8, s0, s1, n = 4e5, q = 0.01, seed = 1)
  ex <- dnorm(0.8, 1) / dnorm(0.8, 0)
  expect_lt(abs(r$rr / ex - 1), 0.05)
  expect_lt(abs(r$bf / ex - 1), 0.06)
  # two dimensions, independent coordinates: the product of the two ratios
  t0 <- function(n) cbind(rnorm(n, 1), rnorm(n, 0.5))
  t1 <- function(n) cbind(rnorm(n, 0), rnorm(n, 0))
  r <- abcbf(c(0.8, 0.4), t0, t1, n = 4e5, q = 0.01, seed = 2)
  ex <- ex * dnorm(0.4, 0.5) / dnorm(0.4, 0)
  expect_lt(abs(r$rr / ex - 1), 0.06)
  expect_identical(nrow(r$prof), 8L)
  expect_equal(r$prof$bf, r$prof$a0 / r$prof$a1, tolerance = 1e-14)
})

test_that("abcbf seeds, distances and edge cases", {
  set.seed(3)
  s0 <- .Random.seed
  f <- function(n) rnorm(n)
  a <- abcbf(0, f, f, n = 200, seed = 9)
  expect_identical(.Random.seed, s0)
  expect_identical(abcbf(0, f, f, n = 200, seed = 9), a)
  l1 <- function(o, x) rowSums(abs(x - rep(o, each = nrow(x))))
  r <- abcbf(c(0, 0), function(n) matrix(1, n, 2),
             function(n) matrix(3, n, 2), n = 50, tol = 2, dist = l1,
             seed = 1)
  expect_identical(r$acc[["h1"]], 0L)
  expect_identical(r$bf, Inf)
})

test_that("abcbf refusals", {
  f <- function(n) rnorm(n)
  e <- function(m, ...) expect_error(abcbf(...), m, fixed = TRUE)
  e("abcbf: `sim0` and `sim1` must be functions of `n`.", 0, 1, f)
  e("abcbf: `prior` must be two numbers.", 0, f, f, prior = 1)
  e("abcbf: `q` must be one number strictly between 0 and 1.", 0, f, f,
    q = 1)
  e(paste("abcbf: `sim0(n)` must return n finite summaries, a matrix of n",
          "rows and 2 columns."), c(0, 0), f, f, seed = 1)
  e("abcbf: `dist` must return one finite distance, at least 0, per row.",
    0, f, f, dist = function(o, x) -1, seed = 1)
  e("abcbf: `tol` must be at least 0.", 0, f, f, tol = -1)
})
