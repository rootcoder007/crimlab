# rndtst(alt = "abs"): the count of |T*| >= |T| (Kaye 2020, Handbook of
# Forensic Statistics, sec. 2.8.2, glass refractive indices).

gk <- c(1.51844, 1.51848, 1.51844, 1.51850, 1.51840, 1.51848, 1.51846,
        1.51846, 1.51844, 1.51848)
gq <- c(1.51848, 1.51850, 1.51848, 1.51844, 1.51846)

test_that("rndtst abs reproduces the glass permutation test by enumeration", {
  y <- c(gk, gq)
  tr <- rep(0:1, c(10, 5))
  r <- rndtst(y, tr, alt = "abs", nperm = 5000)
  expect_true(r$exact)
  expect_identical(r$alt, "abs")
  expect_equal(r$nassign, 3003, tolerance = testthat_tolerance())
  # 0.4462 by enumeration; the book's 0.44 is from 9,999 random
  # permutations, within three of their standard errors of it
  expect_equal(round(r$tab$p, 4), 0.4462)
  expect_lt(abs(r$tab$p - 0.44), 3 * sqrt(0.44 * 0.56 / 9999))
  # independent: every choice of the 5 questioned among 15
  cb <- utils::combn(15, 5)
  t0 <- mean(gq) - mean(gk)
  ts <- apply(cb, 2, function(i) mean(y[i]) - mean(y[-i]))
  tol <- 1e-9 * (abs(t0) + max(abs(y)))
  expect_equal(r$tab$p, mean(abs(ts) >= abs(t0) - tol), tolerance = 1e-12)
  # the two-sided p and the interval are unchanged by "abs"
  r2 <- rndtst(y, tr, nperm = 5000)
  expect_equal(r2$tab$p, 2 * min(mean(ts >= t0 - tol), mean(ts <= t0 + tol)),
               tolerance = 1e-12)
  expect_equal(r$tab[c("lo", "hi")], r2$tab[c("lo", "hi")],
      tolerance = testthat_tolerance())
  expect_equal(r$tab$est, r2$tab$est, tolerance = testthat_tolerance())
})

test_that("rndtst abs with random draws counts the observed once", {
  set.seed(1)
  y <- rnorm(30)
  tr <- rep(0:1, 15)
  r <- rndtst(y, tr, alt = "abs", nperm = 199, seed = 4)
  expect_false(r$exact)
  tol <- 1e-9 * (abs(r$tab$stat) + max(abs(y)))
  expect_equal(r$tab$p, (1 + sum(abs(r$dist) >= abs(r$tab$stat) - tol)) / 200,
               tolerance = 1e-12)
})

test_that("rndtst abs is refused for the ratio statistic", {
  y <- c(1, 0, 1, 1, 0, 0, 1, 0)
  expect_error(rndtst(y, rep(c(1, 0), 4), block = rep(1:4, each = 2),
                      stat = "ratio", alt = "abs"), "abs")
})
