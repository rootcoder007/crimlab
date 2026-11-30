# The Bayesian scaling pages of R/svb.R: the posterior summaries are those
# of the returned draws, and a seed fixes the chain.

test_that("bamscl() summaries are those of its draws", {
  set.seed(1)
  z <- matrix(rnorm(5), 20, 5, byrow = TRUE) * runif(20, 0.5, 1.5) +
    matrix(rnorm(100, 0, 0.3), 20)
  r <- bamscl(z, nsamp = 60, burn = 20, seed = 3)
  expect_equal(unname(r$zeta), unname(colMeans(r$draws)), tolerance = 1e-10)
  expect_equal(unname(r$sd), unname(apply(r$draws, 2, sd)),
               tolerance = 1e-10)
  expect_identical(bamscl(z, nsamp = 60, burn = 20, seed = 3), r)
})

test_that("bmdsf() posterior means are those of its aligned draws", {
  set.seed(2)
  d <- as.matrix(dist(matrix(rnorm(16), 8)))
  r <- bmdsf(d, nsamp = 40, burn = 10, seed = 4)
  expect_equal(unname(r$pos), unname(apply(r$draws, c(2, 3), mean)),
               tolerance = 1e-10)
  expect_identical(bmdsf(d, nsamp = 40, burn = 10, seed = 4), r)
})

test_that("cjrirt() summaries are those of its chains", {
  set.seed(3)
  v <- (outer(rnorm(15), rnorm(10), "*") + matrix(rnorm(150), 15) > 0) * 1
  r <- cjrirt(v, nsamp = 50, burn = 10, seed = 5, chains = TRUE)
  expect_equal(unname(drop(r$ideal)),
               unname(drop(apply(r$xchain, c(2, 3), mean))),
               tolerance = 1e-10)
  expect_identical(cjrirt(v, nsamp = 50, burn = 10, seed = 5, chains = TRUE),
                   r)
})

test_that("anomin(), ordirt(), dynirt() and bunfld() repeat with a seed", {
  set.seed(4)
  v <- (outer(rnorm(12), rnorm(14), "*") + matrix(rnorm(168), 12) > 0) * 1
  a <- anomin(v, nsamp = 20, burn = 5, seed = 6, minvotes = 5)
  expect_equal(unname(a$ideal[, 1]), unname(colMeans(a$draws$X[, , 1])),
               tolerance = 1e-10)
  expect_identical(anomin(v, nsamp = 20, burn = 5, seed = 6, minvotes = 5), a)
  y <- matrix(sample(1:3, 120, TRUE), 30)
  expect_identical(ordirt(y, nsamp = 20, burn = 5, seed = 7),
                   ordirt(y, nsamp = 20, burn = 5, seed = 7))
  expect_identical(dynirt(v, period = rep(1:2, 7), nsamp = 20, burn = 5,
                          seed = 8),
                   dynirt(v, period = rep(1:2, 7), nsamp = 20, burn = 5,
                          seed = 8))
  th <- matrix(runif(60, 0, 100), 12)
  b <- bunfld((100 - th) / 50, nsamp = 20, burn = 5, seed = 9)
  expect_identical(bunfld((100 - th) / 50, nsamp = 20, burn = 5, seed = 9), b)
})
