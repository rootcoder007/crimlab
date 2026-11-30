test_that("spfprd reproduces HSM sample problem 10.12.1", {
  n0 <- 10000 * 1.5 * 365 * 1e-6 * exp(-0.312)
  expect_equal(round(n0, 3), 4.008)
  r <- spfprd(n0, cmf = c(1.17, 1.09, 1.01, 1.07), cal = 1.10)
  expect_output(print(r))
  expect_equal(round(r$tab$npred, 1), 6.1)
  expect_equal(r$tab$npred, n0 * 1.17 * 1.09 * 1.01 * 1.07 * 1.1,
               tolerance = 1e-12)
})

test_that("spfprd EB and calibration follow their formulas", {
  n0 <- c(2.1, 3.4, 0.8)
  cm <- matrix(c(1, 1.1, 0.9, 1.2, 1, 1), 3)
  x <- c(4, 2, 1)
  r <- spfprd(n0, cmf = cm, cal = 1.2, obs = x, k = c(0.2, 0.3, 0.4))
  np <- n0 * apply(cm, 1, prod) * 1.2
  w <- 1 / (1 + c(0.2, 0.3, 0.4) * np)
  e <- w * np + (1 - w) * x
  expect_equal(r$tab$nexp, e, tolerance = 1e-12)
  expect_equal(r$tab$var, (1 - w) * e, tolerance = 1e-12)
  expect_equal(r$chat, sum(x) / sum(n0 * apply(cm, 1, prod)),
      tolerance = testthat_tolerance())
  expect_equal(spfprd(1:2)$tab$npred, 1:2, tolerance = testthat_tolerance())
})

test_that("spfprd refusals", {
  expect_error(spfprd(0), "positive")
  expect_error(spfprd(1:2, cmf = 1:3), "one value per site")
  expect_error(spfprd(1:2, cmf = matrix(1, 3, 2)), "a row per site")
  expect_error(spfprd(1, k = 1), "needs `obs`")
  expect_error(spfprd(1:2, obs = 1), "one value per site")
  expect_error(spfprd(1:3, obs = 1:3, k = 1:2), "one number or one per site")
})

test_that("spfprd project-level EB reproduces HSM sample problem 6", {
  # worksheet SP6A: Npredicted and k of two segments and an intersection,
  # 15 crashes observed on the project as a whole
  r <- spfprd(c(6.084, 0.525, 2.857), obs = 15, k = c(0.16, 2.36, 0.54),
              proj = TRUE)
  p <- r$proj
  expect_equal(p$npred, 9.466, tolerance = 1e-12)
  expect_equal(round(p$nw0, 3), 10.981)
  expect_equal(round(p$nw1, 3), 3.342)
  expect_equal(round(p$w0, 3), 0.463)
  expect_equal(round(p$n0, 3), 12.438)
  expect_equal(round(p$w1, 3), 0.739)
  expect_equal(round(p$n1, 3), 10.910)
  expect_equal(round(p$nexp, 1), 11.7)
  expect_equal(round(r$tab$nw1, 3), c(0.987, 1.113, 1.242))
  # the formulas written out
  np <- c(6.084, 0.525, 2.857)
  k <- c(0.16, 2.36, 0.54)
  w0 <- 1 / (1 + sum(k * np^2) / sum(np))
  w1 <- 1 / (1 + sum(sqrt(k * np)) / sum(np))
  expect_equal(p$nexp, (w0 * sum(np) + (1 - w0) * 15 +
                          w1 * sum(np) + (1 - w1) * 15) / 2,
               tolerance = 1e-14)
  expect_error(spfprd(np, obs = c(1, 2, 3), k = k, proj = TRUE),
               "single number")
  expect_error(spfprd(np, obs = 15, proj = TRUE), "needs `obs` and `k`")
  expect_error(spfprd(np, proj = NA), "`proj` must")
})
