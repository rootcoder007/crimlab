# Branches moved into internal helpers when long or complex functions were
# split: each refusal and path below is pinned so the split changes nothing.

test_that("abcbf refusals moved into its helpers", {
  f <- function(n) rnorm(n)
  e <- function(m, ...) expect_error(abcbf(...), m, fixed = TRUE)
  e("abcbf: `dist` must be NULL or a function.", 0, f, f, dist = 1)
  e(paste("abcbf: `sim1(n)` must return n finite summaries, a matrix of n",
          "rows and 1 columns."), 0, f, function(n) matrix(0, n, 2),
    seed = 1)
  e("abcbf: `dist` must return one finite distance, at least 0, per row.",
    0, f, f, dist = function(o, x) rep("a", nrow(x)), seed = 1)
  e("abcbf: `q` must be one number strictly between 0 and 1.", 0, f, f,
    q = 0)
})

test_that("abcbf with a tolerance ignores q", {
  s0 <- function(n) rep(0, n)
  s1 <- function(n) rep(1, n)
  r <- abcbf(0.2, s0, s1, n = 10, tol = 0.5, q = 7, seed = 1)
  expect_identical(r$tol, 0.5)
  expect_identical(r$acc[["h1"]], 0L)
  expect_identical(r$acc[["h0"]], r$n[["h0"]])
  expect_identical(sum(r$n), 10L)
})
