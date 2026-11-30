# cjpost(): conjugate beta-binomial and gamma-Poisson summaries.

test_that("cjpost beta-binomial matches the closed forms of sec. 3.2.1", {
  r <- cjpost(3, 50, a = 2, b = 5, level = 0.9, thr = c(0.03, 0.1))
  expect_output(print(r))
  expect_s3_class(r, "cjpost")
  expect_equal(unname(r$post), c(5, 52), tolerance = testthat_tolerance())
  m <- 5 / 57
  expect_equal(r$tab$mean, m, tolerance = 1e-14)
  expect_equal(r$tab$var, 5 * 52 / (57^2 * 58), tolerance = 1e-14)
  # the posterior mean as a weighted average, c = (a + b) / (a + b + n)
  cc <- 7 / 57
  expect_equal(r$tab$wt, cc, tolerance = 1e-14)
  expect_equal(r$tab$mean, cc * 2 / 7 + (1 - cc) * 3 / 50, tolerance = 1e-14)
  expect_equal(c(r$tab$lo, r$tab$hi), stats::qbeta(c(0.05, 0.95), 5, 52),
               tolerance = 1e-14)
  # P(theta > thr) by numerical integration of the posterior density
  i <- stats::integrate(function(t) dbeta(t, 5, 52), 0.03, 1,
                        rel.tol = 1e-12)$value
  expect_equal(r$thr$pthr[1], i, tolerance = 1e-9)
  # prior predictive P(X >= 3): beta-binomial by brute force
  pk <- vapply(0:50, function(k) {
    stats::integrate(function(t) dbinom(k, 50, t) * dbeta(t, 2, 5), 0, 1,
                     rel.tol = 1e-12)$value
  }, 0)
  expect_equal(r$tab$ptail, sum(pk[4:51]), tolerance = 1e-8)
})

test_that("cjpost gamma-Poisson matches sec. 3.2.2", {
  r <- cjpost(9, 1, "pois", a = 16, b = 4, thr = 4)
  expect_equal(unname(r$post), c(25, 5), tolerance = testthat_tolerance())
  expect_equal(r$tab$mean, 5, tolerance = 1e-14)
  expect_equal(r$tab$var, 1, tolerance = 1e-14)
  expect_equal(r$tab$wt, 0.8, tolerance = 1e-14)
  expect_equal(r$thr$pthr, stats::pgamma(4, 25, 5, lower.tail = FALSE),
               tolerance = 1e-14)
  # P[x deaths] = b^a Gamma(a + x) / (x! Gamma(a) (b + 1)^(a + x))
  px <- function(k) {
    exp(16 * log(4) + lgamma(16 + k) - lfactorial(k) - lgamma(16) -
          (16 + k) * log(5))
  }
  expect_equal(r$tab$ptail, 1 - sum(px(0:8)), tolerance = 1e-12)
  expect_equal(cjpost(0, 2, "pois")$tab$ptail, 1,
      tolerance = testthat_tolerance())
})

test_that("cjpost edge cases", {
  r <- cjpost(0, 0)
  expect_equal(r$tab$mean, 0.5)
  expect_equal(r$tab$wt, 1, tolerance = testthat_tolerance())
  expect_equal(cjpost(10, 10)$tab$median, stats::qbeta(0.5, 11, 1),
      tolerance = testthat_tolerance())
  expect_equal(cjpost(2, 0.5, "pois")$post[["b"]], 1.5)
})

test_that("cjpost refuses impossible inputs", {
  expect_error(cjpost(5, 3), "at most")
  expect_error(cjpost(1.5, 3), "x")
  expect_error(cjpost(1, 3.5), "n")
  expect_error(cjpost(1, 3, a = 0), "a")
  expect_error(cjpost(1, 3, level = 1), "level")
  expect_error(cjpost(1, 3, thr = 2), "thr")
})

test_that("cjpost plot and print", {
  pdf(NULL)
  on.exit(dev.off())
  d <- plot(cjpost(3, 50, a = 0.5, b = 0.5))
  expect_setequal(unique(d$series), c("prior", "posterior"))
  expect_true(all(is.finite(d$y)))
  d2 <- plot(cjpost(9, 1, "pois", a = 16, b = 4))
  expect_true(all(d2$x >= 0))
  expect_output(print(cjpost(3, 50)), "Beta posterior")
})
