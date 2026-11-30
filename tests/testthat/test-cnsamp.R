# cnsamp(): expected values from the handbook (Taroni, Bozza and Biedermann
# 2021, sec. 5.3.2.3), closed forms and a finite-population posterior built
# independently (prior on the count of positives times the hypergeometric
# likelihood).

test_that("cnsamp reproduces the handbook's prior expected losses", {
  r <- cnsamp(0, 0, loss = c(1e5, 1e5))
  expect_equal(r[["el0"]], c(d1 = 5000, d2 = 95000), tolerance = 1e-12)
  expect_identical(r[["dec0"]], "d1")
  expect_equal(r[["prior"]], c(h1 = 0.95, h2 = 0.05), tolerance = 1e-12)
  r <- cnsamp(0, 0, a = 3, b = 0.3, loss = c(1e5, 1e5))
  # "approximately 0.6"; 1 - pbeta(.95, 3, .3) = 0.59497...
  expect_equal(round(r[["prior"]][["h2"]], 3), 0.595)
  expect_identical(r[["dec0"]], "d2")
  expect_equal(r[["evpi"]], r[["el"]][["d2"]], tolerance = testthat_tolerance())
})

test_that("cnsamp posterior is Beta(a + z, b + n - z)", {
  r <- cnsamp(18, 20, thr = 0.8, a = 2, b = 1, loss = c(3, 1))
  # integral of the Beta(20, 3) density above 0.8, by quadrature
  p2 <- integrate(function(t) t^19 * (1 - t)^2 / beta(20, 3), 0.8, 1,
                  rel.tol = 1e-12)$value
  expect_equal(r[["post"]][["h2"]], p2, tolerance = 1e-10)
  expect_equal(r[["el"]], c(d1 = 3 * p2, d2 = 1 - p2), tolerance = 1e-10)
  expect_identical(r[["dec"]], if (3 * p2 < 1 - p2) "d1" else "d2")
  expect_equal(r[["vsi"]], min(r[["el0"]]) - min(r[["el"]]),
      tolerance = testthat_tolerance())
})

test_that("cnsamp sample size under the uniform prior is 58", {
  r <- cnsamp(0, 0)
  expect_identical(r[["nreq"]], 58)
  # closed form: smallest m with 1 - thr^(m + 1) >= prob
  for (th in c(0.5, 0.9, 0.99)) for (p in c(0.9, 0.99)) {
    m <- ceiling(log(1 - p) / log(th) - 1 - 1e-12)
    expect_identical(cnsamp(0, 0, thr = th, prob = p)[["nreq"]], max(0, m))
  }
})

test_that("cnsamp finite consignment equals the hypergeometric posterior", {
  nn <- 40
  n <- 10
  z <- 9
  a <- 1.5
  b <- 0.7
  th <- 0.7
  x <- 0:nn
  pr <- exp(lchoose(nn, x) + lbeta(a + x, b + nn - x) - lbeta(a, b))
  ps <- pr * dhyper(z, x, nn - x, n)
  ps <- ps / sum(ps)
  r <- cnsamp(z, n, thr = th, a = a, b = b, nc = nn)
  expect_equal(r[["post"]][["h2"]], sum(ps[x > th * nn]), tolerance = 1e-12)
  expect_equal(r[["prior"]][["h2"]], sum(pr[x > th * nn]), tolerance = 1e-12)
  # 0.95 * 100 is 95: theta = 95 / 100 is H1, not H2
  r <- cnsamp(95, 100, nc = 100)
  expect_equal(r[["post"]][["h2"]], 0, tolerance = testthat_tolerance())
})

test_that("cnsamp finite sample size is the first m found by a scan", {
  nn <- 60
  th <- 0.9
  p <- 0.9
  h2 <- function(m) {
    x <- 0:nn
    pr <- exp(lchoose(nn, x) + lbeta(1 + x, 1 + nn - x) - lbeta(1, 1))
    ps <- pr * dhyper(m, x, nn - x, m)
    sum(ps[x > th * nn]) / sum(ps)
  }
  m <- 0
  while (h2(m) < p) m <- m + 1
  expect_identical(cnsamp(0, 0, thr = th, nc = nn, prob = p)[["nreq"]], m)
  expect_lt(m, nn)
})

test_that("cnsamp edge cases and refusals", {
  r <- cnsamp(0, 0, nc = 1)
  expect_equal(r[["post"]][["h2"]], 0.5)
  expect_identical(cnsamp(0, 0, b = 1e-3, prob = 0.99)[["nreq"]], 0)
  m <- cnsamp(0, 0, a = 0.5, b = 50, thr = 0.99, prob = 0.99)[["nreq"]]
  f <- function(k) pbeta(0.99, 0.5 + k, 50, lower.tail = FALSE)
  expect_gte(f(m), 0.99)
  expect_lt(f(m - 1), 0.99)
  e <- function(m, ...) expect_error(cnsamp(...), m, fixed = TRUE)
  e("cnsamp: `z` must be at most `n`.", 3, 2)
  e("cnsamp: `z` must be a whole number.", 1.5, 2)
  e("cnsamp: `thr` must be one number strictly between 0 and 1.", 1, 2,
    thr = 1)
  e("cnsamp: `prob` must be one number strictly between 0 and 1.", 1, 2,
    prob = 0)
  e("cnsamp: `a` must be positive.", 1, 2, a = 0)
  e("cnsamp: `loss` must be two numbers.", 1, 2, loss = 1)
  e("cnsamp: `loss` must be positive.", 1, 2, loss = c(1, -1))
  e("cnsamp: `nc` must be at least `n`.", 1, 5, nc = 4)
  e("cnsamp: `n` must be finite, with no missing values.", 1, NA)
})
