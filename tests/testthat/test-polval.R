# polval(): the sample-mean estimator and its standard error against the
# cell formulas worked by hand, the AIPW score algebra against a hand
# computation, several actions, costs, and the refusals.

test_that("polval: sample means by cells match the hand computation", {
  y <- c(1, 2, 3, 5, 2, 4, 6, 8)
  d <- c(1, 1, 0, 0, 1, 1, 0, 0)
  pol <- rep(c(1, 0), each = 4)
  # cell 1: treated mean 1.5 (var 0.5), control 4 (var 2); cell 2:
  # treated 3 (var 2), control 7 (var 2); shares 1/2
  r <- polval(y, d, pol)
  expect_s3_class(r, "polval")
  expect_identical(r$mthd, "means")
  expect_equal(r$est$est, 0.5 * 1.5 + 0.5 * 7, tolerance = 1e-14)
  expect_equal(r$est$se, sqrt(0.25 * 0.5 / 2 + 0.25 * 2 / 2),
               tolerance = 1e-14)
  expect_equal(r$est$lo, 4.25 - qnorm(0.975) * sqrt(0.3125),
               tolerance = 1e-14)
  r2 <- polval(y, d, pol, 0.5, level = 0.9)
  expect_identical(r2$est$term, c("value", "value2", "diff"))
  expect_equal(r2$est$est, c(4.25, 3.875, 0.375), tolerance = 1e-14)
  expect_equal(r2$est$se, sqrt(c(0.3125, 0.203125, 0.203125)),
               tolerance = 1e-14)
  expect_equal(r2$est$z[3], 0.375 / sqrt(0.203125), tolerance = 1e-14)
  expect_equal(r2$est$p[3], 2 * pnorm(-0.375 / sqrt(0.203125)),
               tolerance = 1e-14)
  expect_equal(r2$est$hi[3], 0.375 + qnorm(0.95) * sqrt(0.203125),
               tolerance = 1e-14)
  expect_equal(r2$cells$share, c(0.5, 0.5))
  expect_equal(r2$cells$mean1, c(1.5, 3))
  # logical rule, row order, cost
  o <- c(5, 2, 8, 1, 7, 3, 6, 4)
  expect_equal(polval(y[o], d[o], pol[o] == 1, 0.5)$est$est, r2$est$est,
               tolerance = 1e-14)
  expect_equal(polval(y, d, pol, 0.5, cost = 2)$est$est,
               c(4.25 - 1, 3.875 - 1, 0.375), tolerance = 1e-14)
  # treat-all against treat-none is the difference in means
  a <- polval(y, d, 1, 0)$est
  expect_equal(a$est[3], mean(y[d == 1]) - mean(y[d == 0]),
      tolerance = testthat_tolerance())
  expect_equal(a$se[3], sqrt(var(y[d == 1]) / 4 + var(y[d == 0]) / 4),
      tolerance = testthat_tolerance())
})

test_that("polval: AIPW scores and their value match the hand numbers", {
  y <- c(1, 0, 2, 3)
  d <- c(1, 0, 1, 0)
  m1 <- c(1.5, 1, 1, 2)
  m0 <- c(0.5, 0.5, 1, 2)
  # g1 = 0.5, 1, 3, 2; g0 = 0.5, -0.5, 1, 4 at ps = 0.5
  g <- .pqsc("polval", y, d, m1, m0, 0.5)
  expect_equal(unname(g), cbind(c(0.5, -0.5, 1, 4), c(0.5, 1, 3, 2)),
      tolerance = testthat_tolerance())
  r <- polval(y, d, c(1, 0, 1, 0), m1 = m1, m0 = m0, ps = 0.5)
  expect_identical(r$mthd, "scores")
  expect_equal(r$est$est, 1.75, tolerance = 1e-14)
  expect_equal(r$est$se, sqrt(13.25 / 3 / 4), tolerance = 1e-14)
  rs <- polval(score = g, pol = c(1, 0, 1, 0), cost = 0.5)
  expect_equal(rs$est$est, 1.5, tolerance = 1e-14)
  # a lottery and a difference: mean of the score differences
  rd <- polval(score = g, pol = c(1, 0, 1, 0), pol2 = 0.5)
  v <- c(0.5, -0.5, 3, 4) - (g[, 1] + g[, 2]) / 2
  expect_equal(rd$est$est[3], mean(v), tolerance = 1e-14)
  expect_equal(rd$est$se[3], sd(v) / 2, tolerance = 1e-14)
  # unequal propensities
  ps <- c(0.2, 0.4, 0.5, 0.8)
  g2 <- .pqsc("polval", y, d, m1, m0, ps)
  expect_equal(g2[, "g1"], m1 + d * (y - m1) / ps,
      tolerance = testthat_tolerance())
  expect_equal(g2[, "g0"], m0 + (1 - d) * (y - m0) / (1 - ps),
      tolerance = testthat_tolerance())
})

test_that("polval: several actions from a score matrix", {
  g <- cbind(1:4, 2, 4:1)
  r <- polval(score = g, pol = c(1, 2, 3, 3), pol2 = cbind(1, 0, 0)[
    rep(1, 4), ])
  expect_equal(r$est$est, c(1.5, 2.5, -1), tolerance = 1e-14)
  expect_equal(r$est$se, c(sd(c(1, 2, 2, 1)), sd(1:4), sd(c(0, 0, -1, -3)))
               / 2, tolerance = 1e-14)
  rc <- polval(score = g, pol = c(1, 2, 3, 3), cost = c(0, 1, 2))
  expect_equal(rc$est$est, mean(c(1, 1, 0, -1)), tolerance = 1e-14)
  expect_error(polval(score = g, pol = c(1, 2, 4, 3)),
               "polval: `pol` must be an action from 1 to 3")
})

test_that("polval: agreement of means and scores in a trial", {
  set.seed(11)
  n <- 4000
  x <- runif(n)
  d <- rbinom(n, 1, 0.5)
  y <- 1 + (x - 0.4) * d + rnorm(n, sd = 0.3)
  # true value of treating x > 0.4: 1 + E[(x - 0.4)+] = 1 + 0.18
  a <- polval(y, d, x > 0.4)$est
  b <- polval(y, d, x > 0.4, m1 = 1 + x - 0.4, m0 = 1, ps = 0.5)$est
  expect_lt(abs(a$est - 1.18), 3 * a$se)
  expect_lt(abs(b$est - 1.18), 3 * b$se)
  expect_lt(abs(a$est - b$est), 0.02)
})

test_that("polval: refusals and edge cases", {
  y <- c(1, 2, 3, 5, 2, 4, 6, 8)
  d <- c(1, 1, 0, 0, 1, 1, 0, 0)
  expect_error(polval(y, d, c(1, NA, 1, 1, 0, 0, 0, 0)),
               "polval: `pol` must be finite, with no missing values")
  expect_error(polval(y, d, 1.5), "polval: `pol` must be between 0 and 1")
  expect_error(polval(y, d, c(1, 0)), "polval: `pol` must have one value")
  expect_error(polval(y, 2 * d, 1), "polval: `d` must be 0 or 1")
  expect_error(polval(numeric(0), numeric(0), 1),
               "polval: `y` must have at least one value")
  expect_error(polval(1, 1, 1), "polval: a group of rows")
  expect_error(polval(score = cbind(1, 2), pol = 1),
               "polval: at least two rows")
  # a rule that treats where one treated row exists
  expect_error(polval(y, d, c(1, 0, 0, 0, 0, 0, 0, 0)),
               "fewer than two rows in an arm it needs")
  expect_error(polval(y, d, 1, m1 = y), "polval: `m1`, `m0` and `ps`")
  expect_error(polval(y, d, 1, m1 = y, m0 = y, ps = 1),
               "polval: `ps` must be above 0 and below 1")
  expect_error(polval(score = 1:4, pol = 1), "polval: `score` must be")
  expect_error(polval(y, d, 1, level = 1), "polval: `level` must be")
  # constant outcome: zero standard error
  r <- polval(rep(1, 8), d, rep(c(1, 0), 4))
  expect_identical(r$est$se, 0)
  expect_output(print(r), "polval: value of a policy by sample means")
})
