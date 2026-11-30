# ebwt(): the balance constraints, a closed form, cbatt() and the 'ebal'
# package.

test_that("one binary covariate: the closed form", {
  d <- c(1, 1, 1, 1, 0, 0, 0, 0, 0, 0)
  x <- c(1, 1, 1, 0, 1, 0, 0, 0, 0, 1)
  e <- ebwt(d, x)
  # treated mean 3/4; controls: 2 of 6 with x = 1
  w <- e$w[d == 0]
  expect_equal(w[x[d == 0] == 1], rep(4 * 0.75 / 2, 2), tolerance = 1e-8)
  expect_equal(w[x[d == 0] == 0], rep(4 * 0.25 / 4, 4), tolerance = 1e-8)
  expect_equal(e$w[d == 1], rep(1, 4), tolerance = testthat_tolerance())
  expect_equal(e$bal$m0w, 0.75, tolerance = 1e-8)
  expect_equal(unname(e$lam), log((0.75 / 2) / (0.25 / 4)), tolerance = 1e-6)
})

test_that("moments balanced exactly, the KL optimum, base weights", {
  set.seed(2)
  x <- cbind(a = rnorm(200), b = rexp(200))
  d <- rbinom(200, 1, plogis(0.8 * x[, 1] - 0.5 * x[, 2]))
  e <- ebwt(d, x, mom = 2)
  c0 <- cbind(x, x^2)[d == 0, ]
  w <- e$w[d == 0]
  expect_equal(sum(w), sum(d), tolerance = testthat_tolerance())
  expect_equal(unname(colSums(c0 * w) / sum(d)),
               unname(colMeans(cbind(x, x^2)[d == 1, ])), tolerance = 1e-7)
  expect_identical(e$bal$var, c("a", "b", "a^2", "b^2"))
  expect_lt(e$maxg, 1e-8)
  # the weights are q exp(lam' c) up to a constant
  lw <- log(w) - c(c0 %*% e$lam)
  expect_lt(diff(range(lw)), 1e-6)
  q <- runif(200, 0.5, 2)
  eq <- ebwt(d, x, q = q)
  r <- eq$w[d == 0] / q[d == 0]
  lr <- log(r) - c(x[d == 0, ] %*% eq$lam)
  expect_lt(diff(range(lr)), 1e-6)
})

test_that("the effect on the treated equals cbatt(est = \"ebal\")", {
  set.seed(1)
  x <- matrix(rnorm(400), 200)
  d <- rbinom(200, 1, plogis(x[, 1]))
  y <- 2 * d + x[, 1] - x[, 2] + rnorm(200)
  e <- ebwt(d, x, y = y)
  cb <- cbatt(y, d, x, est = "ebal", tgt = "att", reps = 2, seed = 1)$res$est
  expect_equal(e$att, cb, tolerance = 1e-6)
  expect_equal(e$att, mean(y[d == 1]) - sum(e$w[d == 0] * y[d == 0]) / sum(d),
               tolerance = 1e-12)
  # ebal stops by default when the means are within 1 of each other
  # (constraint.tolerance = 1): here 6.5e-5 apart; ebwt() balances them to
  # 1e-13, so ebalance() of ebal was asked for the same (1e-10); its
  # weights stored in ref/ebwt.txt by dev/ref/ebwt.R
  eb <- refget("ebwt")
  expect_equal(c(sum(x), sum(d)), eb$inp, tolerance = 1e-12,
               info = "inputs changed")
  expect_equal(e$w[d == 0] / sum(e$w[d == 0]), eb$w, tolerance = 1e-10)
})

test_that("refusals", {
  x <- c(1, 2, 3, 4, 5, 6)
  d <- c(1, 1, 0, 0, 0, 0)
  expect_error(ebwt(d, x), "cannot be met")
  expect_error(ebwt(d, cbind(x, 2 * x)), "collinear")
  expect_error(ebwt(d, cbind(x, 1)), "constant")
  expect_error(ebwt(c(1, 1, 1, 1, 1, 1), x), "both arms")
  expect_error(ebwt(d, x[-1]), "one row per unit")
  expect_error(ebwt(d, x, mom = 4), "mom")
  expect_error(ebwt(d, x, q = rep(-1, 6)), "positive")
  expect_error(ebwt(d, x, q = 1:5), "one value per unit")
  expect_error(ebwt(d, x, tol = 0), "positive")
  ok <- ebwt(c(1, 0, 1, 0, 0, 0), c(2, 1, 4, 3, 5, 2), y = 1:6)
  expect_true(is.finite(ok$att))
  expect_output(print(ok), "entropy balancing")
})
