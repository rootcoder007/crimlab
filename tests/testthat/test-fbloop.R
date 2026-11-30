# fbloop(): the share after one day against its exact expectation (both
# updates, by enumerating the three outcomes), the long-run behaviour the
# model predicts, and the refusals. Tolerances are four Monte Carlo
# standard errors.

test_that("fbloop: one day, exact expectations", {
  lam <- c(0.3, 0.6)
  e0 <- 0.15 * 2 / 3 + 0.3 * 1 / 3 + 0.55 * 0.5
  e1 <- 0.15 * 3 / 4 + 0.3 * 1 / 4 + 0.55 * 0.5
  a <- fbloop(lam, days = 1, nrep = 40000, seed = 1)
  expect_output(print(a))
  b <- fbloop(lam, days = 1, nrep = 40000, seed = 1, fix = TRUE)
  expect_lt(abs(a$tab$mean[1] - e0), 4 * a$tab$sd[1] / 200)
  expect_lt(abs(b$tab$mean[1] - e1), 4 * b$tab$sd[1] / 200)
  # the shares a single run can take after one day
  expect_true(all(a$final[, 1] %in% c(1 / 3, 1 / 2, 2 / 3)))
  expect_true(all(abs(b$final[, 1] - c(1 / 4, 1 / 2, 3 / 4)[
    match(round(b$final[, 1], 12), round(c(1 / 4, 1 / 2, 3 / 4), 12))]) <
      1e-12))
  expect_equal(rowSums(a$final), rep(1, 40000),
      tolerance = testthat_tolerance())
})

test_that("fbloop: equal rates spread, unequal rates run away", {
  eq <- fbloop(c(0.2, 0.2), days = 300, nrep = 400, seed = 2)
  eqf <- fbloop(c(0.2, 0.2), days = 300, nrep = 400, seed = 2, fix = TRUE)
  expect_lt(abs(eq$tab$mean[1] - 0.5), 4 * eq$tab$sd[1] / 20)
  expect_lt(abs(eqf$tab$mean[1] - 0.5), 4 * eqf$tab$sd[1] / 20)
  expect_gt(eq$tab$sd[1], 0.15)
  expect_lt(eqf$tab$sd[1], eq$tab$sd[1])
  un <- fbloop(c(0.6, 0.3), days = 2000, nrep = 200, seed = 3)
  unf <- fbloop(c(0.6, 0.3), days = 2000, nrep = 200, seed = 3, fix = TRUE)
  expect_gt(un$tab$mean[1], 2 / 3 + 0.1)
  expect_lt(abs(unf$tab$mean[1] - 2 / 3), 0.03)
  expect_equal(unf$tab$target, c(2, 1) / 3, tolerance = testthat_tolerance())
})

test_that("fbloop: output, seed, refusals", {
  r <- fbloop(c(a = 0.1, b = 0.2, c = 0.3), days = 5, nrep = 7, seed = 4,
              prior = c(1, 2, 3))
  expect_s3_class(r, "fbloop")
  expect_identical(dim(r$final), c(7L, 3L))
  expect_identical(nrow(r$share), 15L)
  expect_identical(r$tab$region, c("a", "b", "c"))
  expect_equal(r$share$mean[r$share$day == 5], unname(colMeans(r$final)),
      tolerance = testthat_tolerance())
  expect_identical(r, fbloop(c(a = 0.1, b = 0.2, c = 0.3), days = 5,
                             nrep = 7, seed = 4, prior = c(1, 2, 3)))
  set.seed(1)
  x <- runif(1)
  set.seed(1)
  fbloop(c(0.1, 0.2), days = 3, nrep = 2, seed = 9)
  expect_identical(runif(1), x)
  expect_output(print(r), "fbloop: 7 runs of 5 days, urn update")
  expect_error(fbloop(0.5), "at least two regions")
  expect_error(fbloop(c(0.5, 1.5)), "between 0 and 1")
  expect_error(fbloop(c(0, 0)), "above 0")
  expect_error(fbloop(c(0.1, 0.2), prior = c(1, 2, 3)), "one per region")
  expect_error(fbloop(c(0.1, 0.2), days = 0), "at least 1|between")
  expect_error(fbloop(c(0.1, 0.2), days = 1e6, nrep = 1e3), "5e7")
})
