# cateq(): groups, group means and standard errors by hand, the
# differences and the Romano-Wolf stepdown written out on the same
# draws, ties, folds, and the refusals.

test_that("cateq: groups, effects and differences by hand", {
  g <- c(1, 3, 2, 6, 5, 9)
  r <- cateq(1:6, score = g, q = 3, nrep = 0)
  expect_s3_class(r, "cateq")
  expect_identical(r$group, c(1L, 1L, 2L, 2L, 3L, 3L))
  expect_equal(r$grp$n, c(2, 2, 2), tolerance = testthat_tolerance())
  expect_equal(r$grp$tau, c(1.5, 3.5, 5.5))
  expect_equal(r$grp$est, c(2, 4, 7), tolerance = 1e-14)
  # variances 2, 8, 8 over 2 rows
  expect_equal(r$grp$se, c(1, 2, 2), tolerance = 1e-14)
  expect_equal(r$grp$lo, c(2, 4, 7) - qnorm(0.975) * c(1, 2, 2),
               tolerance = 1e-14)
  expect_equal(r$dif$est, c(2, 5), tolerance = 1e-14)
  expect_equal(r$dif$se, sqrt(c(5, 5)), tolerance = 1e-14)
  expect_equal(r$dif$z, c(2, 5) / sqrt(5), tolerance = 1e-14)
  expect_equal(r$dif$p, 2 * pnorm(-c(2, 5) / sqrt(5)), tolerance = 1e-14)
  expect_true(all(is.na(r$dif$padj)))
  # the same from the two-column scores, the nuisances, another order
  expect_equal(cateq(1:6, score = cbind(1, 1 + g), q = 3, nrep = 0)$grp,
               r$grp, tolerance = testthat_tolerance())
  o <- c(4, 1, 6, 2, 5, 3)
  r2 <- cateq((1:6)[o], score = g[o], q = 3, nrep = 0)
  expect_equal(r2$grp, r$grp, tolerance = testthat_tolerance())
  expect_identical(r2$group, r$group[o])
  # ranking within folds: fold 1 rows 1-3, fold 2 rows 4-6
  rf <- cateq(1:6, c("a", "a", "a", "b", "b", "b"), score = g, q = 3,
              nrep = 0)
  expect_identical(rf$group, c(1L, 2L, 3L, 1L, 2L, 3L))
  expect_equal(rf$grp$est, c(3.5, 4, 5.5), tolerance = 1e-14)
})

test_that("cateq: scores from nuisances and the stepdown written out", {
  set.seed(5)
  n <- 400
  x <- runif(n)
  d <- rbinom(n, 1, 0.5)
  y <- d * 3 * x + rnorm(n)
  tau <- 3 * x + rnorm(n)
  fold <- rep(1:4, each = 100)
  r <- cateq(tau, fold, y, d, m1 = 1.5, m0 = 0, ps = 0.5, nrep = 2000,
             seed = 9)
  g <- 1.5 + d * (y - 1.5) / 0.5 - (1 - d) * y / 0.5
  grp <- integer(n)
  for (k in 1:4) {
    i <- fold == k
    grp[i] <- ceiling(5 * rank(tau[i]) / 100)
  }
  expect_equal(r$group, grp, tolerance = testthat_tolerance())
  est <- unname(tapply(g, grp, mean))
  se <- unname(sqrt(tapply(g, grp, var) / 80))
  expect_equal(r$grp$est, as.vector(est), tolerance = 1e-12)
  expect_equal(r$grp$se, as.vector(se), tolerance = 1e-12)
  # Romano and Wolf (2005) stepdown, algorithm 4.1 with p-values, on the
  # draws cateq() makes
  ds <- sqrt(se[-1]^2 + se[1]^2)
  z <- (est[-1] - est[1]) / ds
  set.seed(9)
  s <- diag(se[-1]^2) + se[1]^2
  nul <- sweep(matrix(rnorm(2000 * 4), 2000) %*% chol(s), 2, ds, "/")
  o <- order(abs(z), decreasing = TRUE)
  pa <- numeric(4)
  for (j in 1:4) {
    mx <- apply(abs(nul[, o[j:4], drop = FALSE]), 1, max)
    pa[j] <- mean(mx >= abs(z[o[j]]))
    if (j > 1) pa[j] <- max(pa[j], pa[j - 1])
  }
  expect_equal(r$dif$padj[o], pa, tolerance = 2e-3)
  expect_true(all(r$dif$padj >= r$dif$p - 0.02))
  # the random number state is restored
  set.seed(1)
  a <- runif(1)
  set.seed(1)
  cateq(tau, fold, score = g, nrep = 50)
  expect_identical(runif(1), a)
  # rising group effects under a true ranking
  expect_gt(r$grp$est[5] - r$grp$est[1], 0.5)
  expect_silent({
    pdf(NULL)
    plot(r)
    dev.off()
  })
  expect_output(print(r), "cateq: average treatment effects in 5 groups")
})

test_that("cateq: ties and refusals", {
  g <- c(1, 3, 2, 6, 5, 9)
  # tied predictions share a group: 1, 1 | 2, 2, 2, 2 cannot fill three
  expect_error(cateq(c(1, 1, 1, 1, 2, 3), score = g, q = 3),
               "cateq: group 1 has fewer than two rows")
  r <- cateq(c(1, 1, 1, 2, 2, 2), score = g, q = 2, nrep = 0)
  expect_identical(r$group, c(1L, 1L, 1L, 2L, 2L, 2L))
  expect_error(cateq(rep(1, 6), score = g, q = 2),
               "cateq: group 1 has fewer than two rows")
  expect_error(cateq(1:5, score = g), "cateq: `tau` must have one value")
  expect_error(cateq(1:6, 1:5, score = g, q = 2),
               "cateq: `fold` must have one value per observation, 6")
  expect_error(cateq(1:6, score = g, q = 1), "cateq: `q` must be at least 2")
  expect_error(cateq(c(1:5, NA), score = g, q = 2),
               "cateq: `tau` must be finite, with no missing values")
  expect_error(cateq(1:6, score = g, q = 2, nrep = -1),
               "cateq: `nrep` must be at least 0")
  expect_error(cateq(1:6, score = g, q = 7),
               "cateq: group 1 has fewer than two rows")
  # constant scores: zero standard errors, no adjusted p-values
  r0 <- cateq(1:6, score = rep(2, 6), q = 2)
  expect_identical(r0$grp$se, c(0, 0))
  expect_true(is.na(r0$dif$padj))
})
